# MR — new CLI specification

> **Status: migration — the gsmr and mtcojo commands are implemented.** The
> commands specified here are shipped as `gcta64 gsmr <exposure-list>
> <outcome-list> ...` and `gcta64 mtcojo <trait-list> ...`: the
> typed entry parses the new option names with its own
> parser and runs the GSMR and mtCOJO analyses directly through the
> parameterized `run_gsmr_analysis`/`run_mtcojo_analysis` entry points with a
> local `MROptions`, without a legacy argv detour and without going through
> the v2 option map for the analysis options. The target syntax stays the one
> documented below; since the Phase-1 entry switch the typed command is the
> top-level entry and the former `next` prefix is retired.
> The legacy raw flags keep the legacy parser,
> diagnostics and raw flags byte-identical to the reference binary, and the
> v2 module entry points (`GSMR::register_option`/`process_main`,
> `MTCOJO::register_option`/`process_main`) are unchanged. Nothing in this
> file changes scientific behavior; the semantics described here are the
> existing analysis semantics surfaced under new names, and the new-CLI
> artifacts are byte-identical to the equivalent legacy runs. The machine
> readable companion record is the `mr` family of
> `tests/cli_capability_ledger.json`, audited by
> `tests/audit_cli_capability_ledger.py`
> (`ctest -R cli.capability_ledger.audit`).

This slice covers the summary-data Mendelian-randomization triggers of the
legacy option space: `--gsmr-file <exposure-list> <outcome-list>` becomes the
gsmr command and `--mtcojo-file <trait-list>` the mtcojo command. Both read
GWAS summary statistics, an LD reference panel and LD score directories; the
analysis lives in `MRAnalysis` and its `GSMR`/`MTCOJO` subclasses and is
called, not changed.

## Command syntax

    gcta64 gsmr <exposure-list> <outcome-list> [options]
    gcta64 mtcojo <trait-list> [options]

- The command word is positional and mandatory; option names are
  lower-kebab-case. The command word carries the family, so the legacy
  trigger prefixes dissolve into the positionals and the command-exclusive
  modifiers lose their prefix (`--gsmr-direction` becomes `--direction`,
  `--mtcojo-bxy` becomes `--bxy-file`), while the established shared names
  (`--ref-ld-chr`, `--heidi-thresh`, `--gsmr-ld-fdr`, `--gsmr2-beta`, ...)
  stay unchanged.
- Every run requires `--out <prefix>` and exactly one of `--bfile <prefix>`
  or `--mbfile <list>`: the PLINK fileset is the LD reference panel both
  analyses read through the shared v2 loader (marker alleles, reference
  frequencies and the sample keep list). A run without it is a usage error.
- `gsmr` requires the two list positionals (exposure trait lists, outcome
  trait lists); `mtcojo` requires the one trait-list positional. Every list
  line is `<trait-name> <summary-file> [population-prevalence [sample-prevalence]]`,
  exactly as the legacy `--gsmr-file`/`--mtcojo-file` readers parse it.
- `mtcojo` additionally requires the LD score pair (`--ref-ld-chr` and
  `--w-ld-chr`): the workflow estimates SNP heritability and genetic
  correlations before conditioning, and every legacy mtCOJO run without the
  pair hard-errored. The gsmr command takes the pair only together with
  `--sample-overlap 0` (see the sample-overlap rules below).

Migration-period run contract: help exits 0, parse and usage errors exit 2
before the log file is created or any data is read, and runtime analysis
failures keep the legacy diagnostics with exit 1. Successful runs write the
same artifacts as the equivalent legacy invocation, byte for byte.

## Reusable option slices

The commands assemble three typed slices shared with the other typed
families plus the analysis-layer `MROptions`. The headers never leak CLI11;
the per-command cross-option rules live in the command parser
(`src/cli/MrCli.cpp`).

- `RuntimeOptions` (`--out`, `--threads`) — shared with the other typed
  families.
- `GenotypeInputOptions` — the PLINK LD reference panel slice (`--bfile` xor
  `--mbfile`, `--keep`, `--remove`, `--extract`, `--exclude`, `--chr`,
  `--autosome`, `--maf`, `--max-maf`, `--update-ref-allele`,
  `--update-freq`), registered by `add_genotype_input_options`. The runner
  feeds these values into the shared v2 loader registration exactly like the
  legacy GSMR/mtCOJO runs do. `--update-sex` is not registered: the MR
  analyses never read individual sex, so the spelling could only ever be
  ignored. BGEN and PLINK2 reference panels (`--bgen`, `--pfile`, ...) are
  outside the migration slice and are usage errors.
- `MROptions` (`include/analysis/mendelian_randomization/MROptions.h`) — the
  analysis option struct of the GSMR/mtCOJO workflows. The parser fills it
  directly; its defaults are the scientific defaults of the legacy
  `consume_common_mr_options` parser. The legacy v2 raw-flag path keeps its
  own `register_option`/`process_main` behavior unchanged.

## Shared options

These established domain names are kept unchanged. Their argument grammar,
ranges and defaults are the existing semantics of
`consume_common_mr_options`, carried over as is:

| Option | Argument / range | Default | Typed config (`MROptions`) |
|---|---|---|---|
| `--ref-ld-chr <dir>` | LD score directory | unset | `ref_ld_dir_` (trailing `/` appended) |
| `--w-ld-chr <dir>` | LD weight directory | unset | `w_ld_dir_` (trailing `/` appended) |
| `--diff-freq <x>` | finite real, `[0, 1]` | `0.2` | `freq_thresh_` |
| `--gwas-thresh <x>` | finite real, `[0, 1]` | `5e-8` | `gwas_thresh_` |
| `--heidi-thresh <std> [global]` | one or two finite reals, `[0, 1]` | `0.01 0.01` | `std_heidi_thresh_`, `global_heidi_thresh_` |
| `--gsmr-ld-fdr <x>` | finite real, `[0, 1]` | `0.05` | `ld_fdr_thresh_` |
| `--clump-kb <x>` | finite real, `[0, 1e6]` | `10000` | `clump_wind_size_` |
| `--clump-r2 <x>` | finite real, `[0, 1]` | `0.05` | `clump_r2_thresh_` |
| `--snp-min <n>` | integer, `[0, 1000000]` | `10` | `nsnp_gsmr_` |
| `--gsmr2-beta` | flag | off | `gsmr_beta_version_ = 1` |

`--heidi-thresh` keeps the legacy resolution: one value sets the single-SNP
threshold and also zeroes the multi-SNP threshold when it is `0`; two values
set both thresholds. `--snp-min` renames `--gsmr-snp-min` and absorbs its
`--gsmr-snp` alias; one name replaces both, as in the MLMA command. Real
values reject NaN and infinity at parse time (the legacy `atof` path let
them slip through the range checks); integer options reject non-integer
spellings the legacy `atoi` silently truncated.

## `gsmr` reference

Generalized summary-data-based Mendelian randomization over every
exposure/outcome pair, with the HEIDI-outlier filtering. Replaces the legacy
`--gsmr-file <exposure-list> <outcome-list>` trigger; the two list files are
the positional arguments of the command.

| Option | Argument / range | Default | Typed config (`MROptions`) |
|---|---|---|---|
| `<exposure-list> <outcome-list>` | two existing file positionals | required | `exposure_list_`, `outcome_list_` |
| `--direction <n>` | `0` \| `1` \| `2` | `0` | `gsmr_direction_` (0 forward, 1 reverse, 2 bidirectional) |
| `--sample-overlap <n>` | `0` \| `1` | unset (`-9`) | `gsmr_so_alg_` (0 LD score regression, 1 correlation of SNP effects) |
| `--effect-plot` | flag | off | `effect_plot_` |

Sample-overlap rules (the legacy path read the LD score pair only for the
LDSC mode and silently ignored it otherwise, and the LDSC reading hard-errored
without the pair; the new CLI rejects the useless combinations at parse
time):

- `--sample-overlap 0` requires `--ref-ld-chr` and `--w-ld-chr`.
- `--ref-ld-chr`/`--w-ld-chr` require `--sample-overlap 0`.
- `--sample-overlap 1` rejects the LD score pair (the correlation mode does
  not read it).
- Without `--sample-overlap` the run assumes no sample overlap, exactly like
  the legacy default.

Combination and conflict rules:

- `--bfile` xor `--mbfile`; `--out` is required.
- `--maf` stays in `[0, 0.5]`, `--max-maf` in `(0, 0.5]`, and `--maf` cannot
  exceed `--max-maf` (the same validation the shared loader applies at
  runtime, surfaced at parse time).
- The mtCOJO-only `--bxy-file` is rejected, as are the mtCOJO positionals.
- No other positionals; unknown or legacy-spelled options are usage errors,
  not warnings.

Artifacts, with `<out>` the `--out` prefix:

| Artifact | Condition |
|---|---|
| `<out>.gsmr` | every run; the bxy table |
| `<out>.eff_plot.gz` | `--effect-plot` and enough instruments; the SNP instrument effects |
| `<out>.pleio_snps` | HEIDI outliers were filtered |
| `<out>.freq.badsnps`, `<out>.badsnps`, `<out>.mono.badsnps` | the QC side effects of the frequency-difference, bad-SNP and monomorphism filters |
| `<out>.log` | every run after the parse contract passed |

## `mtcojo` reference

Multi-trait conditional and joint analysis of GWAS summary data. Replaces
the legacy `--mtcojo-file <trait-list>` trigger; the trait list is the
positional argument of the command. The first list line is the target trait,
the remaining lines the covariate traits.

| Option | Argument | Default | Typed config (`MROptions`) |
|---|---|---|---|
| `<trait-list>` | one existing file positional | required | `mtcojo_list_` |
| `--bxy-file <file>` | existing file | unset | `mtcojo_bxy_file_` (the external covariate bxy estimates; legacy `--mtcojo-bxy`) |

The command shares the threshold table above: `--diff-freq`, `--gwas-thresh`,
`--heidi-thresh`, `--gsmr-ld-fdr`, `--clump-kb`, `--clump-r2`, `--snp-min`
and `--gsmr2-beta` all feed the mtCOJO workflow. `--direction`,
`--sample-overlap` and `--effect-plot` are not offered: the legacy mtCOJO
path parsed them into `MROptions` but never read them, and the new CLI does
not offer options that would be ignored. `--ref-ld-chr` and `--w-ld-chr` are
required (see the command syntax).

Artifacts, with `<out>` the `--out` prefix:

| Artifact | Condition |
|---|---|
| `<out>.mtcojo.cma` | every run; the conditional association table |
| `<out>.badsnps`, `<out>.freq.badsnps`, `<out>.mono.badsnps` | the QC side effects |
| `<out>.pleio_snps` | HEIDI outliers were filtered during the bxy estimation |
| `<out>.log` | every run after the parse contract passed |

## Preserved legacy quirks

- **`--gsmr-ld-fdr` and `--gsmr2-beta` keep their names.** They are the
  published GSMR2 option names and are shared by both commands, so the
  family prefix stays although the command word does not carry it.
- **`--heidi-thresh 0` alone disables both HEIDI thresholds**, exactly as in
  `consume_common_mr_options`; `--heidi-thresh 0 <global>` keeps the explicit
  global value.
- **The mtCOJO path without the LD score pair died in the legacy run**
  (runtime error, exit 1, after the log opened). The new CLI requires the
  pair at parse time (exit 2, no log), matching what every successful legacy
  run needed rather than reproducing the failure path.
- **Parse-time strictness moves some legacy runtime failures to exit 2**:
  nonexistent list files, nonexistent bxy files and missing LD directories
  fail the `ExistingFile`/`ExistingDirectory` validators before the log
  opens, while wrong-but-parseable file contents keep failing at runtime
  with the legacy diagnostics and exit 1.

## No-op and alias handling

| Legacy flag | New CLI | Kind |
|---|---|---|
| `--gsmr-file <expo> <outc>` | `gsmr <exposure-list> <outcome-list>` | command alias |
| `--mtcojo-file <traits>` | `mtcojo <trait-list>` | command alias |
| `--gsmr-direction <n>` | `--direction <n>` | rename (gsmr-only) |
| `--gsmr-so <n>` | `--sample-overlap <n>` | rename (gsmr-only) |
| `--gsmr-snp-min <n>` | `--snp-min <n>` | rename (absorbs the `--gsmr-snp` alias) |
| `--mtcojo-bxy <file>` | `--bxy-file <file>` | rename (mtcojo-only) |
| `--ref-ld-chr` / `--w-ld-chr` / `--diff-freq` / `--gwas-thresh` / `--heidi-thresh` / `--gsmr-ld-fdr` / `--clump-kb` / `--clump-r2` / `--gsmr2-beta` / `--effect-plot` | same names | established names (shared threshold surface; the GSMR2 published names stay) |
| `--bfile` / `--mbfile` / `--keep` / `--remove` / `--extract` / `--exclude` / `--chr` / `--autosome` / `--maf` / `--max-maf` / `--update-ref-allele` / `--update-freq` | same names | shared LD reference panel slice |
| `--out` / `--threads` | same names | shared runtime slice |
| `--gsmr-alg` | *omitted* | obsolete (superseded by `--gsmr-direction`; the legacy path hard-errored, the new CLI rejects the spelling at parse time) |
| `--heidi-snp` | *omitted* | discontinued (the legacy path hard-errored; `--snp-min` is the successor) |
| `--clump-p1` | *omitted* | discontinued (the legacy path hard-errored; `--gwas-thresh` is the successor) |
| `--gsmr-direction` / `--gsmr-so` / `--effect-plot` on mtcojo | *omitted* | accepted-but-ignored in the legacy parse; suppressed (see the mtcojo reference) |
| `--pheno` / `--mpheno` / `--qcovar` / `--covar` / `--update-sex` / `--gxe` | *omitted* | disabled-option suppression (the summary-data family never reads them) |
| `--bgen` / `--pfile` / `--mbgen` / ... | *omitted* | outside the migration slice (the reference panel is `--bfile`/`--mbfile`) |

## Differential test matrix

Every row maps a new-CLI capability to legacy behavior that existing oracle
tests already cover; the ledger references the same ctest names. All names
below exist in `ctest --show-only` today.

| New CLI capability | Legacy invocation under test | Oracle ctest |
|---|---|---|
| `gsmr` default with `--direction`, `--effect-plot` | `--gsmr-file ... --gsmr-direction 2 --effect-plot` | `workflow.gsmr`, `workflow.gsmr_effect_multi`, `cli.next_mr.artifacts` |
| gz summary statistics | `--gsmr-file` with `.ma.gz` lists | `workflow.gsmr_compressed_flip`, `cli.next_mr.artifacts` |
| HEIDI outliers and the pleio artifact | `--gsmr-snp-min` with HEIDI active | `workflow.gsmr_heidi`, `cli.next_mr.artifacts` |
| LD pruning of correlated instruments | `--gsmr-snp-min --heidi-thresh 0` | `workflow.gsmr_correlated`, `cli.next_mr.artifacts` |
| `mtcojo` default with the external bxy | `--mtcojo-file ... --mtcojo-bxy` | `workflow.mtcojo`, `cli.next_mr.artifacts` |
| gz summary statistics (mtCOJO) | `--mtcojo-file` with `.ma.gz` lists | `workflow.mtcojo_compressed_flip`, `cli.next_mr.artifacts` |
| beta-based multi-SNP HEIDI | `--gsmr2-beta --gsmr-snp-min 5 --heidi-thresh 0 0.3` | `workflow.mtcojo_beta_heidi`, `cli.next_mr.artifacts` |
| clumping window | `--clump-kb 0 --gsmr-snp-min 9` | `workflow.mtcojo_clump_prune`, `cli.next_mr.artifacts` |
| reference allele index zero | flipped first `--bfile` marker | `workflow.mtcojo_reference_index_zero`, `cli.next_mr.artifacts` |
| QC side effects | missing values, allele mismatches | `workflow.mtcojo_qc_badsnps`, `workflow.mtcojo_qc`, `cli.next_mr.artifacts` |
| legacy flag-value errors | `--gsmr-file`/`--mtcojo-file` with bad values | `error.gsmr_option_matrix`, `error.mtcojo_ld_errors`, `cli.next_mr.errors` |
| implementation: parser contract | — | `cli.mr_cli` |
| implementation: byte-identical artifacts | the equivalent legacy invocations | `cli.next_mr.artifacts` |
| implementation: help/usage/runtime contract | — | `cli.next_mr.errors` |

The old oracle tests stay unchanged; they keep pinning the legacy surface
that the migration period preserves. The implementation ctests added by
this slice:

| Implementation ctest | Pins |
|---|---|
| `cli.mr_cli` | parser: defaults, typed mapping of every option and slice, both commands, the HEIDI threshold resolutions, the sample-overlap/LD-score interactions, the required LD pair of mtcojo, help (exit 0), usage errors (exit 2) including the legacy triggers, aliases and the obsolete/discontinued spellings, the disabled shared surface, range/NaN/Inf rejections and the cross-option conflicts |
| `cli.next_mr.artifacts` | byte-identical `.gsmr`/`.eff_plot.gz`/`.pleio_snps` and `.mtcojo.cma`/`.badsnps` vs the equivalent legacy invocations: every scenario at 1 thread and default/HEIDI representatives of each command at 4 threads, across default, compressed, HEIDI, correlated/clump, beta-HEIDI, reference-index-zero and QC |
| `cli.next_mr.errors` | help exits 0 without a log, usage errors exit 2 without a log (missing required options and positionals, LD pair rules, sample-overlap rules, unknown/legacy/obsolete options, value ranges, NaN/Inf), runtime failures exit 1 with a log |
