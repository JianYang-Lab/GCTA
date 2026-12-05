# REML — new CLI specification

> **Status: migration — only the univariate command is implemented.** The
> command specified here is shipped as `gcta64 next reml univariate ...`: the
> migration-period entry point parses the new option names with its own parser
> and runs the same `univariate_reml_workflow` directly, without a legacy argv
> detour, without reading PLINK genotypes and without going through
> `LegacyRemlOptions`. The target syntax stays the one documented below;
> during the migration it is reached through the `next` prefix. Every
> invocation without `next` keeps the legacy parser, diagnostics and raw flags
> byte-identical to the reference binary, and the separate bivariate, HE
> regression and MLMA paths are unchanged. Nothing in this file changes
> scientific behavior; the semantics described here are the existing univariate
> workflow semantics surfaced under new names, and the new-CLI artifacts are
> byte-identical to the equivalent legacy runs. The machine readable companion
> record is the `reml_univariate` family of
> `tests/cli_capability_ledger.json`, audited by
> `tests/audit_cli_capability_ledger.py`
> (`ctest -R cli.capability_ledger.audit`).

This is the third slice of the approved CLI redesign. It covers the univariate
REML command only. Later independent slices — not specified here and not
implemented — cover the bivariate command (`--reml-bivar` and its modifiers),
the HE regressions (`--HEreg`, `--HEreg-bivar`), MLMA, and the SNP prediction
role of `--blup-snp` (which consumes `.indi.blp` files and is not part of the
REML fitting command).

## Command syntax

    gcta64 next reml univariate [options]

- The action word `univariate` is positional and mandatory; option names are
  lower-kebab-case. The `--reml` prefix of the legacy modifiers is dropped
  because the command word already carries the family (`--reml-alg` becomes
  `--algorithm`), while the established domain names without the prefix
  (`--pheno`, `--covar`, `--dc`, ...) stay unchanged.
- The run requires `--out <prefix>` and `--pheno <file>`; a run without either
  is a usage error, not a default-output run.
- The GRM input is exactly one of `--grm <prefix>` or `--mgrm <list>`.
  Specifying both or neither is an error.
- The run reads no PLINK genotype data: the GRM files are the only data input
  beside the phenotype-derived files.

Migration-period run contract: help exits 0, parse and usage errors exit 2
before the log file is created or any data is read, and runtime analysis
failures keep the legacy diagnostics with exit 1. Successful runs write the
same artifacts as the equivalent legacy invocation, byte for byte.

## Reusable option slices

The command is assembled from three typed slices shared with the later REML
families (bivariate, HE, MLMA), declared in `include/cli/RemlOptions.h` with
their CLI11 registration helpers in `src/cli/RemlOptions.cpp`. The headers
never leak CLI11; the slices never depend on `Legacy*Options`, and the
per-command cross-option rules live in the command parser
(`src/cli/RemlCli.cpp`).

- `GrmInputOptions` — the GRM input and manipulation slice: `--grm` xor
  `--mgrm`, `--input-format`, `--grm-cutoff`, `--grm-adj`, `--dc`,
  `--update-sex`, `--keep`, `--remove`.
- `PhenoCovarOptions` — the phenotype and covariate slice: `--pheno`
  (required), `--mpheno`, `--qcovar`, `--covar`.
- `RemlSolverOptions` — the solver slice shared by the univariate and
  bivariate workflows: algorithm, iterations, priors, fixed variance,
  constraint, inversion policy, convergence handling and the output-trigger
  flags.

`RuntimeOptions` (`--out`, `--threads`) is shared with the other `next`
families. The environment/weight inputs, the prevalence and the action word
are univariate capabilities and live in `RemlCommand`.

## Shared options

These established domain names are kept unchanged. Their argument grammar,
validation and filtering semantics are the existing shared semantics, carried
over as is:

| Option | Argument | Established behavior |
|---|---|---|
| `--grm <prefix>` | GRM file prefix | single-GRM input; exactly one of `--grm`/`--mgrm` |
| `--mgrm <list>` | file of GRM prefixes | multi-GRM input; exactly one of `--grm`/`--mgrm`; turns the likelihood-ratio test off by default |
| `--input-format <f>` | `binary` \| `gz` | format of the GRM files; default `binary` (legacy `--grm`/`--grm-bin`/`--mgrm` vs `--grm-gz`/`--mgrm-gz`) |
| `--grm-cutoff <x>` | real, `[0, 2]` | remove individuals related above the cutoff |
| `--grm-adj <x>` | real, `[0, 1]` | adjust the GRM diagonal for sampling errors |
| `--dc <0\|1>` | `0` \| `1` | dosage compensation; requires `--update-sex` |
| `--update-sex <file>` | sex file | set sample sexes from file (needed for `--dc`) |
| `--keep <file>` | sample ID file | keep listed individuals |
| `--remove <file>` | sample ID file | remove listed individuals |
| `--pheno <file>` | phenotype file | required; the analysis trait input |
| `--mpheno <n>` | integer, `>= 1` | 1-based phenotype column to analyse |
| `--qcovar <file>` | covariate file | quantitative covariates |
| `--covar <file>` | covariate file | discrete covariates |
| `--out <prefix>` | output prefix | required; all artifacts derive from it |
| `--threads <n>` | integer, `[1, 1000]` | thread count; default `OMP_NUM_THREADS`, otherwise 1 |

## `reml univariate` reference

Univariate REML variance-component estimation on one GRM or a GRM list.
Replaces the legacy `--reml` trigger with its univariate modifiers. The
bivariate (`--reml-bivar`, `--reml-bivar-*`), HE (`--HEreg*`), MLMA
(`--mlma*`), `--reml-detail` and `--blup-snp` capabilities are not part of
this command and are rejected as unknown options.

| Option | Type / range | Default | Typed config (`univariate_reml_workflow::Options`) |
|---|---|---|---|
| `--algorithm <a>` | `0` \| `1` \| `2` | `0` | `reml_method_` (0 AI-REML, 1 Fisher-scoring, 2 EM) |
| `--maxit <n>` | integer, `[1, 10000]` | `100` | `max_iterations_` |
| `--priors <v...>` | one or more finite reals in `[-10, 1]` | unset | `prior_proportions_` |
| `--priors-var <v...>` | one or more finite reals (negative allowed) | unset | `prior_variances_` |
| `--fixed-var <v...>` | one or more finite reals | unset | `prior_variances_` and `fixed_variance_ = true` |
| `--no-constrain` | flag | off | `no_constraint_` |
| `--inversion <m>` | `0`–`5` | `0` | `inversion_.method_` (0 default LLT, 1 LLT, 2 LU, 3 QR, 4 fallback QR, 5 SVD) |
| `--diag-adj <m>` | `0`–`2` | `0` | `inversion_.diagonal_adjustment_` (0 none, 1 diagonal value, 2 bending) |
| `--diag-mul <x>` | finite real | `0.01` | `inversion_.diagonal_multiplier_` |
| `--no-lrt` | flag | off (on for `--mgrm`) | `no_likelihood_ratio_test_` |
| `--lrt <n...>` | integers, `>= 1` | unset (reduced model drops component 1) | `reduced_component_drop_`; re-enables the test `--mgrm` turned off |
| `--force-converge` | flag | off | `force_converge_` |
| `--allow-no-converge` | flag | off | `no_converge_` |
| `--amzvc` | flag | off | `allow_constrained_run_` |
| `--bending` | flag | off | `bending_` |
| `--diag-one` | flag | off | `unit_diagonal_` |
| `--pred-rand` | flag | off | `predict_random_effects_` |
| `--est-fix` | flag | off | `estimate_fixed_effects_` |
| `--est-fix-varcov` | flag | off | `estimate_fixed_effect_variance_`; implies `--est-fix` |
| `--cvblup` | flag | off | `cross_validation_` |
| `--within-family` | flag | off | `within_family_` |
| `--gxqe <file>` | file | unset | `quantitative_environment_file_` |
| `--gxe <file>` | file | unset | `environment_file_` (ignored without a GRM input, which cannot happen here) |
| `--res-diag <file>` | file | unset | `weight_file_` |
| `--prevalence <x>` | real, `(0, 1)` | unset | `prevalence_` (unset −2 sentinel) |

`association_only_` stays false: the MLMA trigger is not part of this command.
Every other workflow field keeps its scientific default.

Combination and conflict rules:

- `--grm` xor `--mgrm`; `--pheno` and `--out` are required.
- `--dc` requires `--update-sex`.
- `--priors-var` and `--fixed-var` are mutually exclusive; `--fixed-var` fixes
  the variance components at its values.
- `--no-lrt` and `--lrt` are mutually exclusive.
- `--pred-rand` and `--cvblup` are mutually exclusive.
- `--force-converge` and `--allow-no-converge` combine freely, as in legacy.
- The likelihood-ratio test runs by default for a single GRM (reduced model
  drops component 1) and is off by default for `--mgrm`; `--lrt` re-enables it
  with an explicit component list.
- Unknown or legacy-spelled options (`--reml`, `--reml-bivar`, `--reml-detail`,
  `--reml-bendV`, `--blup-snp`, `--bfile`, ...) on the command are usage
  errors, not warnings.

Artifacts, with `<out>` the `--out` prefix:

| Artifact | Condition |
|---|---|
| `<out>.hsq` | every run |
| `<out>.indi.blp` | `--pred-rand` |
| `<out>.indi.cvblp` | `--cvblup` |

`--est-fix`/`--est-fix-varcov` extend the `.hsq` table with the fixed-effect
rows instead of writing extra files.

## Typed config mapping

All new CLI options map onto the existing `univariate_reml_workflow::Options`
fields; no analysis-layer types are added. The runner lives in
`src/cli/LegacyOptions.cpp` beside the other `next` runners and feeds the
workflow directly:

| Field | Set by |
|---|---|
| `grm_file_` / `multi_grm_` | `--grm` / `--mgrm` (exactly one) |
| `input_binary_` | `--input-format` |
| `cutoff_` / `adjustment_factor_` / `dosage_compensation_` | `--grm-cutoff` / `--grm-adj` / `--dc` (unset −2 sentinels) |
| `sex_file_` / `keep_file_` / `remove_file_` | `--update-sex` / `--keep` / `--remove` |
| `phenotype_file_` / `selected_trait_` | `--pheno` / `--mpheno` |
| `quantitative_covariate_file_` / `covariate_file_` | `--qcovar` / `--covar` |
| `quantitative_environment_file_` / `environment_file_` | `--gxqe` / `--gxe` |
| `weight_file_` | `--res-diag` |
| `reml_method_` / `max_iterations_` | `--algorithm` / `--maxit` |
| `inversion_.{method_, diagonal_adjustment_, diagonal_multiplier_}` | `--inversion` / `--diag-adj` / `--diag-mul` |
| `prior_proportions_` / `prior_variances_` | `--priors` / `--priors-var` or `--fixed-var` |
| `fixed_variance_` | `--fixed-var` |
| `no_constraint_` | `--no-constrain` |
| `no_likelihood_ratio_test_` | resolved: `--lrt` on, else `--no-lrt` on, else `--mgrm` on, else off |
| `reduced_component_drop_` | `--lrt` values; default `{1}` |
| `prevalence_` | `--prevalence` (unset −2) |
| `bending_` / `unit_diagonal_` | `--bending` / `--diag-one` |
| `force_converge_` / `no_converge_` / `allow_constrained_run_` | `--force-converge` / `--allow-no-converge` / `--amzvc` |
| `predict_random_effects_` / `cross_validation_` | `--pred-rand` / `--cvblup` |
| `estimate_fixed_effects_` / `estimate_fixed_effect_variance_` | `--est-fix` / `--est-fix-varcov` (implies `--est-fix`) |
| `within_family_` | `--within-family` |
| `output_prefix_` | `--out` |
| `association_only_` | not exposed; always false |

## No-op and alias handling

| Legacy flag | New CLI | Kind |
|---|---|---|
| `--reml` | `reml univariate` | command alias |
| `--grm` / `--grm-bin` | `--grm` (binary `--input-format`) | command alias (shared GRM-input role) |
| `--grm-gz` | `--grm --input-format gz` | composed (shared GRM-input role) |
| `--mgrm` / `--mgrm-bin` | `--mgrm` | command alias (shared GRM-input role) |
| `--mgrm-gz` | `--mgrm --input-format gz` | composed (shared GRM-input role) |
| `--grm-cutoff` / `--grm-cutoff-v1` | `--grm-cutoff` | rename (shared GRM-input role; v1 alias merged) |
| `--grm-adj` | `--grm-adj` | rename (shared GRM-input role) |
| `--dc` | `--dc` | rename (shared GRM-input role, requires `--update-sex`) |
| `--update-sex` | `--update-sex` | rename (shared sample slice) |
| `--keep` / `--remove` | `--keep` / `--remove` | rename (shared sample slice) |
| `--pheno` / `--mpheno` / `--qcovar` / `--covar` | same names | rename (now `--pheno` is required) |
| `--prevalence` | `--prevalence` | rename |
| `--reml-pred-rand` | `--pred-rand` | rename |
| `--cvblup` | `--cvblup` | rename |
| `--reml-est-fix` | `--est-fix` | rename |
| `--reml-est-fix-varcov` | `--est-fix-varcov` | rename (still implies est-fix) |
| `--reml-alg` | `--algorithm` | rename |
| `--reml-no-constrain` | `--no-constrain` | rename |
| `--reml-priors` | `--priors` | rename |
| `--reml-priors-var` | `--priors-var` | rename |
| `--reml-fixed-var` | `--fixed-var` | rename |
| `--reml-no-lrt` | `--no-lrt` | rename |
| `--reml-lrt` | `--lrt` | rename |
| `--reml-maxit` | `--maxit` | rename |
| `--reml-force-converge` | `--force-converge` | rename |
| `--reml-allow-no-converge` | `--allow-no-converge` | rename |
| `--reml-amzvc` | `--amzvc` | rename |
| `--reml-bending` | `--bending` | rename |
| `--reml-diag-one` | `--diag-one` | rename |
| `--reml-diagV-adj` | `--diag-adj` | rename |
| `--reml-diag-mul` | `--diag-mul` | rename |
| `--reml-inv-mtd` | `--inversion` | rename |
| `--reml-res-diag` | `--res-diag` | rename |
| `--gxqe` / `--gxe` | same names | rename |
| `--reml-wfam` | `--within-family` | rename |
| `--reml-bendV` | *omitted* | no-op |
| `--reml-detail` | *omitted* | unsupported |
| `--blup-snp` | *omitted* | unsupported (SNP-prediction role, later slice) |
| `--reml-bivar` and `--reml-bivar-*` | *omitted* | unsupported (bivariate slice) |
| `--HEreg` / `--HEreg-bivar` | *omitted* | unsupported (HE slice) |
| `--mlma` / `--mlma-*` | *omitted* | unsupported (MLMA slice) |

`--reml-bendV` is a legacy no-op: the option handler only prints the flag
name and the workflow has no matching field. The new CLI drops it; passing it
is a usage error, and its absence is not a behavior change.

## Explicit changes to legacy quirks

The new CLI does not reproduce legacy trigger precedence or ignored
combinations bug-for-bug; the scientific behavior of every capability stays
identical, and each rule change is recorded in the ledger:

- **grm + mgrm** — legacy let `--mgrm` silently suppress `--grm` (with a
  warning) and also suppressed `--grm-cutoff`. New CLI: mutually exclusive at
  parse time; the cutoff is rejected only by the input rule it belongs to.
- **mgrm no-lrt default and flag order** — legacy turned the likelihood-ratio
  test off only when `--mgrm` happened to be parsed before `--reml`; with the
  reverse order the test ran on the multi-GRM model with the default drop
  list. New CLI: order-independent — the test is off by default for `--mgrm`
  and an explicit `--lrt` list re-enables it, which matches the natural
  `--mgrm`-first order the differential tests pin.
- **dc without update-sex** — legacy hard-errored at runtime (exit 1, after
  the log opened). New CLI: parse-time rejection with exit 2 and no log.
- **pred-rand behind cvblup** — legacy silently dropped `--reml-pred-rand`
  when `--cvblup` was given. New CLI: mutually exclusive; `--cvblup` also
  writes the individual random effects, so dropping the flag never changes
  the effective output.
- **priors-var with fixed-var** — legacy appended both value lists into one
  vector. New CLI: mutually exclusive; a fixed-component run is expressed by
  `--fixed-var` alone.
- **no-lrt with lrt** — legacy resolved the pair by flag order. New CLI:
  mutually exclusive; the explicit list always means the test runs.
- **`--grm-cutoff` range** — legacy accepted `[-1, 2]` and silently reset any
  other value to the unset sentinel. New CLI: `[0, 2]` enforced at parse time;
  the no-op equivalent of an out-of-range value is omitting the option.
- **`--reml-inv-mtd` / `--reml-diagV-adj` values** — legacy accepted any
  integer; unknown inversion methods cast into the inversion enum and unknown
  diagonal adjustments hit a runtime hard error. New CLI: `{0..5}` and
  `{0, 1, 2}` enforced at parse time.
- **`--reml-priors` range** — legacy rejected values outside `[-10, 1]` with a
  message claiming `(0, 1)`; the new CLI enforces the same acceptance range
  and states it, plus finite-value checks for every real list
  (`--priors-var`/`--fixed-var` keep accepting negative values, as in legacy).
- **`--pheno` required** — legacy errored at runtime (exit 1) when `--reml`
  had no phenotype file. New CLI: required option, exit 2 before the log.
- **`--cojo`/dosage-style input** — the REML command never accepted PLINK
  genotype input; `--bfile` is rejected as unknown instead of being silently
  ignored by the legacy dispatch.

## Differential test matrix

Every row maps a new-CLI capability to legacy behavior that existing oracle
tests already cover; the ledger references the same ctest names. All names
below exist in `ctest --show-only` today.

| New CLI capability | Legacy invocation under test | Oracle ctest |
|---|---|---|
| `univariate` default single-GRM fit | `--reml` | `analysis.reml_grid.univariate` |
| `--no-constrain` / unconverged handling | `--reml-no-constrain`, `--reml-allow-no-converge` | `analysis.reml_grid.no_constrain`, `analysis.reml_grid.allow_no_converge` |
| multi-GRM list (and the no-lrt default) | `--mgrm` before `--reml` | `analysis.reml_matrix.univariate_mgrm` |
| filters, cutoff, adjustment, dc with sex | `--keep/--remove/--update-sex/--grm-cutoff/--grm-adj/--dc` | `analysis.reml_matrix.univariate_filters` |
| liability prevalence on a binary trait | `--prevalence` (+ fixed components) | `analysis.prevalence_oracle.univariate` |
| solver modifiers (algorithm, priors, lrt, pred-rand, est-fix, gxe, gxqe, res-diag, inversion, bending, wfam) | the matching `--reml-*` flags | `cli.legacy_modifiers.reml_controls`, `cli.legacy_modifiers.reml_inputs`, `cli.legacy_commands.reml-variants` |
| option validation (legacy values) | invalid `--reml-alg`/`--reml-maxit`/`--reml-lrt`/... | `cli.flag_error.reml` |
| implementation: parser contract | — | `cli.reml_cli` |
| implementation: byte-identical artifacts | the equivalent legacy invocations | `cli.next_reml.univariate` |
| implementation: help/usage/runtime contract | — | `cli.next_reml.errors` |

The old oracle tests stay unchanged; they keep pinning the legacy surface
that the migration period preserves. The implementation ctests added by this
slice:

| Implementation ctest | Pins |
|---|---|
| `cli.reml_cli` | parser: defaults, typed mapping, slices, lists, aliases, multi-GRM no-lrt default, help (exit 0), usage errors (exit 2) including the legacy spellings and the bendV omission |
| `cli.next_reml.univariate` | byte-identical `.hsq` (plus `.indi.blp`/`.indi.cvblp`) vs the equivalent legacy invocations, across default, no-lrt, mgrm (+lrt), algorithms, maxit, inversion/diagonal variants, bending, priors/priors-var, pred-rand/cvblup, est-fix/varcov, prevalence, filters, covariates, gxe/gxqe/res-diag, gz input, within-family, and 1/4-thread scenarios |
| `cli.next_reml.errors` | help exits 0 without a log, usage errors exit 2 without a log (missing required options, unknown/legacy options, range/NaN/Inf values, conflicts), runtime failures exit 1 with a log |

The bivariate command, HE regressions and MLMA are later slices: their legacy
flags stay legacy-only, and this family claims none of them.
