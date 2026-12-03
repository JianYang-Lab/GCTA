# Known issues

Defects and deliberate quirks that are documented rather than fixed. Most of
them were found by the coverage campaign of December 2026 (commits `81dba9e`
to `0c4d0e8`). Keep this list current when an item is fixed, and do not
"fix" a preserved legacy quirk without an explicit decision: the legacy CLI
must stay byte-identical to the pinned reference binary.

## Unfixed defects

| ID | Symptom | Location | Found by |
|---|---|---|---|
| K1 | `--est-vg MCREML` segfaults in `Geno::freq64`; the whole MCREML path (`fitREML`, `MCREML`, `genRandY`, `estBeta` in FastFAM) cannot run | `src/analysis/fastgwa/FastFAM.cpp` | manual reproduction during the fastGWA matrix work |
| K2 | The v2 `--update-freq` path always throws `std::invalid_argument`: `Geno::init_AF` reads `fields` although `Marker::matchSNPListFile` never fills it | `src/individual/Geno.cpp` | `tests/regression/test_genotype_matrix.py` (`legacy_updates`) |
| K3 | `GenotypeData::filter_impRsq` segfaults when `impRsq_` is empty, after printing the imputation-RSQ warning | `src/individual/GenotypeData.cpp` | `tests/regression/test_genotype_matrix.py` |
| K4 | `Marker::matchSNPListFile` segfaults when the reference-allele file has no allele column | `src/individual/Marker.cpp` | `tests/regression/test_marker_matrix.py` |
| K5 | fastGWA text and `.snpinfo` outputs are opened with a `.bad()` check, so a blocked output path silently succeeds; the `.grm.inv` and c-inf `fopen` results are never checked | `src/analysis/fastgwa/FastFAM.cpp` | `tests/regression/test_fastgwa_matrix.py` (`error_paths`) |
| K6 | `GRM::unify_grm` joins the output directory and the basename without a path separator | `src/analysis/grm/GRM.cpp` | `tests/regression/test_grm_matrix.py` (`grm_operations`) |
| K7 | The header scan of the option-list reader reaches EOF with an empty `line` and calls `line.at(found)`, which throws `std::out_of_range`; the error branches after it are unreachable | `src/cli/OptionFile.cpp` | `tests/option_file_edges_test.cpp` |
| K8 | `remove_bad_snps` tests `snpindx > 0`, so a reference SNP found at index 0 is treated as not found | `src/analysis/mendelian_randomization/MTCOJO.cpp` | code review during the GSMR fix |
| K9 | The bivariate HE regression compares list positions, not GRM individuals, in its cross-trait diagonal correction; this is pinned legacy behavior that the `hereg-bivar` oracle reproduces | `src/analysis/he/HEBivariate.cpp` | `tests/regression/test_he_matrix.py` |
| K10 | `--dosage-mach` or `--dosage-beagle` together with `--cojo-sblup` segfaults because dosage data has no hard-call state; the pinned reference binary has the same defect | `src/cli/LegacyOptions.cpp` dispatch | differential campaign, 2026-11 |
| K11 | `--gwas-adj-pc` output is not reproducible across runs | `src/analysis/pca/` | differential campaign, 2026-11 |
| K12 | Simulated phenotype values (`.phen`) depend on the process RNG; only `.par` is reproducible | `src/analysis/simulation/` | `tests/regression/test_subcommand_families.py` |
| K13 | MBAT prints "Error, all eigenvector are negative" and continues instead of exiting | `src/analysis/fastbat/MBAT.cpp` | code review, 2026-12 |
| K14 | A PgenReader leak is known and not suppressed; the LSan check only runs workflows that do not load genotype data | `tests/run_sanitizer.sh` | Sanitizer gate |
| K15 | `--ld-step` sets `ldSearch`, which no dispatch reads | `src/cli/LegacyLdOptions.cpp` | subcommand work, 2026-12 |
| K16 | `joinPath` computes a path separator but never inserts it; it returns `dir + path`, so callers must pass a directory that already ends with a separator | `src/infra/file_utils.cpp` | infra review, 2026-12 |
| K17 | `--make-grm-alg` without a value crashes with SIGSEGV: `GRM::registerOption` reads `values[0]` of an empty list | `src/analysis/grm/GRM.cpp` | `cli.flag_error.grm` |
| K18 | `--test-covar` on its own crashes with SIGSEGV: `Covar::registerOption` reads `values[0]` of an empty list | `src/individual/Covar.cpp` | `cli.flag_error.data` |

## Preserved legacy quirks

These are intentional for compatibility with the pinned reference binary.

- The `exclude_region_wind` alias refers to `data.extractRegionWind`, so
  `--exclude-region-bp` uses the extraction window.
- `--bfile` without an analysis exits with status 0; the "no analysis has been
  launched" error is unreachable on that path.
- `--make-grm` is also a v2 main: together with v2 flags such as
  `--grm-cutoff` the v2 GRM path runs and the legacy validation is skipped.
- mBAT reads its LD cutoff from `sbat_ld_cutoff`, and fastBAT/mBAT read the
  genomic-control values from the COJO fields.
- `--cojo-actual-geno` is hard-forced off and only prints a deprecation note.
- `--reml-bivar-prevalence` does not set `prevalenceFlag`, so the univariate
  conflict check stays inactive for that spelling.
- Dead branches kept for byte-identical behavior: the GRAMMAR-Gamma
  `Vg = 0.99 * Vp` fallback (`no_constrain` is always set at registration), the
  non-BLAS `divide_parts` fallback (`use_blas` is always set), and the
  `--autosome-x-y`/`--chrx` registration branches (the v2 modules consume or
  reject those flags first).

## Platform caveats

- ARM-only `#else` branches of `#if GCTA_CPU_x86` and Windows-only branches
  are never compiled on the x86 Linux development host. They are audited
  statically after every rename; commit `44984f9` fixed one such regression
  that left pre-rename names in those branches.
- Coverage excludes compiler-generated exception edges from branch coverage
  (about 31% of all branches) and exempts the deleting destructor of the
  abstract `ReferenceData` base, which gcov reports as an artifact.

## Recently fixed

- `0c4d0e8`: out-of-bounds reads in GSMR (`conservativeResize` shrank the row
  space that `meta_snp_name_map_` still indexes), in bivariate HE (per-trait
  cursors advanced past the filtered keep lists), in MTCOJO (a pre-QC SNP
  count reused after filtering), in PC adjustment (genotype indices passed
  where include positions were expected), and a segfault on a BGEN index with
  zero variants (`num_marker` was never set).
- `44984f9`: stale identifiers in ARM-only and Windows-only branches after the
  local-variable rename.
