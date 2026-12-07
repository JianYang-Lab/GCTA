# Known issues

Defects and deliberate quirks that are documented rather than fixed. Most of
them were found by the coverage campaign of December 2026 (commits `81dba9e`
to `0c4d0e8`). Keep this list current when an item is fixed, and do not
"fix" a preserved legacy quirk without an explicit decision: the legacy CLI
must stay byte-identical to the pinned reference binary.

## Unfixed defects

| ID | Symptom | Location | Found by |
|---|---|---|---|
| K9 | The bivariate HE regression compares list positions, not GRM individuals, in its cross-trait diagonal correction; this is pinned legacy behavior that the `hereg-bivar` oracle reproduces | `src/analysis/he/HEBivariate.cpp` | `tests/regression/test_he_matrix.py` |
| K14 | A PgenReader leak is known and not suppressed; the LSan check only runs workflows that do not load genotype data | `tests/run_sanitizer.sh` | Sanitizer gate |
| K15 | `--ld-step` sets `ld_search_`, which no dispatch reads | `src/cli/LegacyLdOptions.cpp` | subcommand work, 2026-12 |
| K19 | `SummaryFile.cpp` uses the same `snp_indx > 0` test fixed in MTCOJO (K8), so a reference SNP at index 0 is treated as not found | `src/data/summary/SummaryFile.cpp` | code review during the K8 fix, 2026-12 |
| K20 | The `.mdl.bin2` stream is opened without a null check (pre-existing TODO) | `src/analysis/fastgwa/FastFAM.cpp` | code review during the K5 fix, 2026-12 |
| K21 | The pinned legacy reference crashes (SIGSEGV in `FastFAM::process_fam_reg`, reading GLMM/SPA state that model loading never initializes) on the burden second step (`--load-model --burden --set-list`) built from an LR/MLM/exact `--model-only` save; the GLMM (`binary`) chain is valid and is the oracle. The typed command fails those models with a clean runtime error instead of reproducing the crash | `src/analysis/fastgwa/FastFAM.cpp` (reference build `2357c4a`) | burden adjudication, 2026-12; pinned by `analysis.fastgwa_matrix.burden_features` |
| K22 | PGEN X-chromosome GRM construction drifted scientifically between HEAD and the pinned reference: the typed `grm build --pfile ... --xchr` matches HEAD raw, not the reference. The X scenario is pinned by the independent numerical oracle and must not be forced to a pinned byte comparison; BGEN X and the other BGEN/PGEN builds keep the normal reference differentials | X-chromosome GRM construction (reference build `2357c4a`) | production adjudication of the BGEN/PGEN typed inputs, 2026-12; pinned by `cli.typed_grm.v2_artifacts` pgen X oracle row |
| K23 | The folded symmetric operator's double product is intermittently wrong in the explicit single-thread context on macOS arm64: `linalg.folded_product.threads` fails in about 24/30 runs with `OMP_NUM_THREADS=4`, with the single-thread result differing from the default and four-thread results by anything from last-bit differences up to 22% relative error depending on allocation and code layout, while the default context still matches the dense reference to ~5e-16. A single-size reproducer (only `num_samples=512` in `tests/folded_product_test.cpp`) fails 10/10 with `MallocPreScribble=1 MallocScribble=1`; `-DEIGEN_DONT_VECTORIZE` eliminates all failures (0/10) but `-O0` does not (10/10); ASan/UBSan and Guard Malloc report nothing, and a standalone `HostFolded` driver does not reproduce it. The root cause is unidentified and is suspected to be in Eigen's vectorized kernels on this platform rather than in the panel logic, so the bitwise double context assertion is kept strict; defining `EIGEN_DONT_VECTORIZE` for `HostFolded.cpp` on Apple is a possible but deliberately unapplied mitigation | `tests/folded_product_test.cpp` (surfaces there; the kernel is `src/linalg/backends/cpu/HostFolded.cpp`) | macOS port verification, 2026-12 |

## Preserved legacy quirks

These are intentional for compatibility with the pinned reference binary.

- The `exclude_region_wind` alias refers to `options.extract_region_wind_`, so
  `--exclude-region-bp` uses the extraction window.
- `--bfile` without an analysis exits with status 0; the "no analysis has been
  launched" error is unreachable on that path.
- `--make-grm` is also a v2 main: together with v2 flags such as
  `--grm-cutoff` the v2 GRM path runs and the legacy validation is skipped.
- mBAT reads its LD cutoff from `sbat_ld_cutoff`, and fastBAT/mBAT read the
  genomic-control values from the COJO fields.
- `--cojo-actual-geno` is hard-forced off and only prints a deprecation note.
- `--reml-bivar-prevalence` does not set `prevalence_flag_`, so the univariate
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

- K1, K5, K8, K10, K11, K12, K13: the analysis fix batch from December 2026
  (MCREML frequency storage, unchecked fastGWA output streams, MTCOJO
  reference index zero, dosage data with `--cojo-sblup`, PC adjustment of
  zero-variance markers, the simulation seed, and the all-negative mBAT
  eigensystem). Fixing K12 changes the simulation random stream: seeded runs
  now reproduce `.phen` byte-for-byte, and because the pinned reference
  ignores `--simu-seed`, the differential manifest compares only the `.par`
  parameter files for the three simulation scenarios.
- K2, K3, K4, K6, K7, K16, K17, K18: the data and CLI fix batch from
  December 2026 (v2 `--update-freq` column, empty imputation RSQ, short
  reference-allele lines, unified GRM paths and `join_path`, option-list EOF,
  and missing values for `--make-grm-alg` and `--test-covar`).
- `0c4d0e8`: out-of-bounds reads in GSMR (`conservativeResize` shrank the row
  space that `meta_snp_name_map_` still indexes), in bivariate HE (per-trait
  cursors advanced past the filtered keep lists), in MTCOJO (a pre-QC SNP
  count reused after filtering), in PC adjustment (genotype indices passed
  where include positions were expected), and a segfault on a BGEN index with
  zero variants (`num_marker` was never set).
- `44984f9`: stale identifiers in ARM-only and Windows-only branches after the
  local-variable rename.
