# MLMA — new CLI specification

> **Status: implemented.** MLMA needs hard-call genotypes. The parser accepts
> the shared genotype input group (`--bfile`, `--mbfile` or a MACH/BEAGLE
> dosage pair), but a dosage source fails at runtime with the explicit
> hard-call diagnostic (the pinned reference crashed there; pinned by
> `cli.typed_mlma.errors`). The commands specified here are shipped
> as `gcta64 mlma model ...` and `gcta64 mlma loco ...`: the typed entry
> parses the new option names with its own parser and runs `MLMAWorkflow::run`
> or `MLMAWorkflow::run_loco` directly, without a legacy argv detour and
> without the deleted `LegacyMlmaOptions` layer. The typed command is the
> top-level entry and the former `next` prefix is retired; the raw `--mlma*`
> flags have been removed from the binary. The pinned legacy reference binary
> keeps the retired raw spellings as the historical oracle of the typed
> differential tests, and the separate REML and HE families have their own
> specifications. Nothing in this file changes scientific behavior; the
> semantics described here are the existing workflow semantics surfaced under
> new names, and the typed artifacts are byte-identical to the equivalent
> reference runs. The machine readable companion record is the `mlma` family
> of `tests/cli_capability_ledger.json`, audited by
> `tests/audit_cli_capability_ledger.py`
> (`ctest -R cli.capability_ledger.audit`).

This slice covers the MLMA triggers of the legacy option space: `--mlma`
becomes the model command and `--mlma-loco` the loco command. The REML fits
are specified in `reml.md`, the HE regressions in `he.md`; the remaining
REML-family triggers stay with the REML family and are not part of this
command tree.

## Command syntax

    gcta64 mlma model [options]
    gcta64 mlma loco [options]

- The action word is positional and mandatory; option names are
  lower-kebab-case. The `--mlma` prefix of the legacy triggers and modifiers
  is dropped because the command word already carries the family
  (`--mlma-subtract-grm` becomes `--subtract-grm`), while the established
  shared names without the prefix (`--pheno`, `--grm`, ...) stay unchanged.
- Every run requires `--out <prefix>`, `--pheno <file>` and exactly one of
  `--bfile <prefix>` or `--mbfile <list>`; a run without one of them is a
  usage error, not a default-output run.
- MLMA is the only genotype-data family entered through model construction: the PLINK
  genotypes are loaded through the shared loader the legacy path uses
  (`apply_next_input` and `read_bfile_genotypes`), and the workflow
  constructs the GRM from those genotypes when no GRM input is given. The
  GRM input is therefore optional: at most one of `--grm <prefix>` or
  `--mgrm <list>`.

Run contract: help exits 0, parse and usage errors exit 2
before the log file is created or any data is read, and runtime analysis
failures keep the legacy diagnostics with exit 1. Successful runs write the
same artifacts as the equivalent invocation on the pinned reference, byte for byte.

## Reusable option slices

The commands assemble five typed slices shared by the typed families. The
headers never leak CLI11; the slices have no dependency on the deleted
raw-flag option layer, and the per-command cross-option rules live in the
command parser (`src/cli/MlmaCli.cpp`).

- `RuntimeOptions` (`--out`, `--threads`) — shared with the other typed
  families.
- The genotype input and filter slice: exactly one of `--bfile`, `--mbfile`
  or a MACH/BEAGLE dosage pair, plus `--keep`, `--remove`, `--extract`,
  `--exclude`, `--chr`, `--autosome`, `--maf`, `--max-maf`,
  `--update-ref-allele` and `--update-freq`, registered by
  `add_dosage_input_options`. Dosage input is parsed but cannot run the MLM
  test; the runner reports the explicit hard-call diagnostic at runtime. The
  `--keep`/`--remove` filters are the genotype-side ones (they feed the
  shared loader exactly like the legacy `--mlma` runs) and are therefore
  registered exactly once per command: `GrmInputOptions` keeps its own
  filter fields at their unset sentinels. `--update-sex` is not registered:
  the legacy MLMA dispatch warned that the option is disabled in this
  analysis.
- `GrmInputOptions` — the GRM input slice, registered through
  `add_optional_grm_file_options` (split out of `add_grm_file_options`,
  which keeps requiring exactly one for the REML/HE commands): at most one
  of `--grm`/`--mgrm`, plus the unified `--input-format` spelling
  (`binary` default, `gz` for the legacy `--grm-gz`/`--mgrm-gz`
  spellings). The manipulation options (`--grm-cutoff`, `--grm-adj`,
  `--dc`, `--update-sex`) are not registered: the legacy MLMA dispatch
  hard-errored `--grm-cutoff` beside `--bfile` and warned that
  `--grm-adj`, `--dc` and `--update-sex` are disabled in this analysis.
- `PhenoCovarOptions` — the required `--pheno`, the `--mpheno` trait
  column (default 1) and the `--qcovar`/`--covar` covariate columns.
- `RemlSolverOptions` under the `Mlma` scope of
  `add_reml_solver_options` — the solver fields the MLMA workflow reads:
  algorithm, iterations, priors, fixed variance, constraint, inversion
  policy, convergence handling and `--within-family`. The likelihood-ratio
  pair (`--no-lrt`/`--lrt`), the pre-iteration pair (`--bending`/
  `--diag-one`) and the output-trigger flags (`--pred-rand`, `--est-fix`,
  `--est-fix-varcov`, `--cvblup`) have no MLMA workflow fields; the legacy
  MLMA dispatch warned them disabled or never read them, so the Mlma scope
  does not register them. The Univariate and Bivariate registration and
  help output stay unchanged.

## Shared options

These established domain names are kept unchanged. Their argument grammar,
validation and filtering semantics are the existing shared semantics,
carried over as is:

| Option | Argument | Established behavior |
|---|---|---|
| `--bfile <prefix>` | PLINK binary fileset prefix | required genotype input; exactly one of `--bfile`/`--mbfile` or a dosage pair |
| `--mbfile <list>` | file of PLINK prefixes | required genotype input; exactly one of `--bfile`/`--mbfile` or a dosage pair |
| `--dosage-mach <dose> <info>` / `--dosage-mach-gz <dose> <info>` / `--dosage-beagle <dose> <info>` | two-file dosage input | accepted by the input group; fails at runtime because the MLM test needs hard calls |
| `--grm <prefix>` | GRM file prefix | optional single-GRM input; at most one of `--grm`/`--mgrm` |
| `--mgrm <list>` | file of GRM prefixes | optional multi-GRM input; at most one of `--grm`/`--mgrm`; incompatible with `--subtract-grm` |
| `--input-format <f>` | `binary` \| `gz` | format of the GRM files; default `binary` (legacy `--grm`/`--grm-bin`/`--mgrm` vs `--grm-gz`/`--mgrm-gz`); requires a GRM input |
| `--subtract-grm <prefix>` | GRM file prefix | secondary GRM the primary `--grm` subtracts (legacy `--mlma-subtract-grm`); requires `--grm` |
| `--inbred` | flag | construct the internal GRM with the inbred diagonal (legacy `--make-grm-inbred`; only read when no GRM input is given, and rejected beside one) |
| `--pheno <file>` | phenotype file | required; the analysis trait input |
| `--mpheno <n>` | integer, `>= 1` | 1-based phenotype column to analyse (default 1) |
| `--qcovar <file>` | covariate file | quantitative covariates |
| `--covar <file>` | covariate file | discrete covariates |
| `--keep <file>` | sample ID file | keep listed individuals (shared loader, applied before the GRM alignment) |
| `--remove <file>` | sample ID file | remove listed individuals (shared loader) |
| `--extract <file>` / `--exclude <file>` | SNP ID files | marker filters of the shared loader |
| `--chr <n>` / `--autosome` / `--maf <x>` / `--max-maf <x>` | marker selectors | shared loader semantics |
| `--update-ref-allele <file>` / `--update-freq <file>` | update files | shared loader semantics |
| `--out <prefix>` | output prefix | required; all artifacts derive from it |
| `--threads <n>` | integer, `[1, 1000]` | thread count; default `OMP_NUM_THREADS`, otherwise 1 |

## Solver options

The solver names drop the `--reml` prefix of the legacy modifiers, exactly
as in the REML command:

| Option | Type / range | Default | Typed config (`MLMAWorkflow::Options`) |
|---|---|---|---|
| `--algorithm <a>` | `0` \| `1` \| `2` | `0` | `reml_method_` (0 AI-REML, 1 Fisher-scoring, 2 EM) |
| `--maxit <n>` | integer, `[1, 10000]` | `100` | `max_iterations_` |
| `--priors <v...>` | one or more finite reals in `[-10, 1]` | unset | `prior_proportions_` |
| `--priors-var <v...>` | one or more finite reals (negative allowed) | unset | `prior_variances_` |
| `--fixed-var <v...>` | one or more finite reals | unset | `prior_variances_` and `fixed_variance_ = true` |
| `--no-constrain` | flag | off | `no_constraint_` |
| `--within-family` | flag | off | `within_family_` |
| `--inversion <m>` | `0`–`5` | `0` | `inversion_.method_` (0 default LLT, 1 LLT, 2 LU, 3 QR, 4 fallback QR, 5 SVD) |
| `--diag-adj <m>` | `0` \| `1` \| `2` | `0` | `inversion_.diagonal_adjustment_` |
| `--diag-mul <x>` | finite real | `0.01` | `inversion_.diagonal_multiplier_` |
| `--force-converge` | flag | off | `force_converge_` |
| `--allow-no-converge` | flag | off | `no_converge_` |
| `--amzvc` | flag | off | `allow_constrained_run_` |
| `--no-adjust-covariates` | flag | off | `no_adjust_covariates_` |

`--no-adjust-covariates` merges the legacy `--mlma-no-adj-covar` (the
deprecated spelling whose echo asked for the successor) and
`--mlma-no-preadj-covar`, which set the same workflow field; one new name
replaces both, and the option only takes effect together with a covariate
input, exactly as in the workflow.

## `mlma model` reference

Ordinary MLM association analysis of every marker. Replaces the legacy
`--mlma` trigger. Without a GRM input the workflow constructs the GRM from
the PLINK genotypes (the internal construction; `--inbred` spells the
inbred diagonal), which the legacy `--mlma` runs did the same way. The
association artifact is `<out>.mlma`.

Combination and conflict rules:

- Exactly one genotype source (`--bfile`, `--mbfile` or a dosage pair);
  `--out` and `--pheno` are required.
- At most one of `--grm`/`--mgrm`; both together or a `--mgrm` list with
  disagreeing GRMs are errors (the list case at runtime, exit 1, as in the
  legacy path).
- `--subtract-grm` requires `--grm` and rejects `--mgrm` (the legacy path
  hard-errored the `--mgrm` combination at runtime after the log opened;
  the new CLI rejects both rules at parse time).
- `--inbred` and `--input-format` are mode-exclusive: the construction-mode
  `--inbred` is rejected beside a GRM input, and the read-mode
  `--input-format` is rejected without one, so neither spelling can
  silently do nothing.
- `--priors-var` and `--fixed-var` are mutually exclusive (both fill the
  one component-value list).
- No positional arguments; unknown or legacy-spelled options are usage
  errors, not warnings.

Typed config (`MLMAWorkflow::Options`): the table above plus
`grm_file_`/`multi_grm_`/`subtract_grm_file_`/`input_binary_` from the GRM
slice, the phenotype fields from the phenotype slice and `inbred_` from
`--inbred`. The workflow fields without a new-CLI option keep their
defaults; `association_only_` and the actual-genotype mode are REML/COJO
concepts and stay unset.

Artifacts, with `<out>` the `--out` prefix:

| Artifact | Condition |
|---|---|
| `<out>.mlma` | every run; the per-marker association table |
| `<out>.log` | every run after the parse contract passed |

## `mlma loco` reference

Leave-one-chromosome-out MLM association analysis. Replaces the legacy
`--mlma-loco` trigger. The option grammar is identical to `mlma model`;
the workflow constructs one leave-one-chromosome-out GRM per chromosome
when no GRM input is given, exactly like the legacy LOCO runs, and the
association artifact is `<out>.loco.mlma`. A genotype set with a single
chromosome keeps the legacy runtime error (exit 1): the LOCO analysis
requires at least two chromosomes.

Artifacts, with `<out>` the `--out` prefix:

| Artifact | Condition |
|---|---|
| `<out>.loco.mlma` | every run; the per-marker association table |
| `<out>.log` | every run after the parse contract passed |

## Preserved legacy quirks

- **internal GRM construction** — without a GRM input both entry points
  construct the GRM from the same loaded genotypes through the same
  workflow code; the differential pins byte identity of the resulting
  association table.
- **`--make-grm-inbred` is not an MLMA trigger in the legacy path** — the
  legacy dispatch always ran the GRM construction for it (the
  `--make-grm` branch precedes the MLMA branch), so no legacy run reaches
  `MLMAWorkflow::Options.inbred_`. The new `--inbred` keeps the workflow
  capability reachable from the command line and is rejected beside
  `--grm`/`--mgrm`, so it can only spell the construction mode it names;
  it has no legacy MLMA equivalent and is pinned by a typed-side smoke run
  instead of a byte comparison.
- **no-adjust alias echo** — the legacy `--mlma-no-adj-covar` spelling
  printed a deprecation note and set the same field as
  `--mlma-no-preadj-covar`; both legacy runs are byte-identical to the new
  `--no-adjust-covariates` run.

## Disabled-option suppression

The legacy MLMA dispatch warned that several shared spellings are disabled
in this analysis and silently ignored them (`--gxe`, `--update-sex`,
`--grm-adj`, `--dc`, `--reml-est-fix`, `--reml-est-fix-varcov`,
`--reml-pred-rand`, `--cvblup`), and `--grm-cutoff` beside `--bfile`
hard-errored. The new CLI removes the whole warning surface by not
offering these options: none of them is registered, so a run cannot carry
an option that would be ignored, and every such spelling is a parse-time
usage error (exit 2, no log). The same applies to the REML-only solver
fields (`--no-lrt`/`--lrt`, `--bending`, `--diag-one`, `--prevalence`,
`--gxqe`, `--res-diag`), which have no MLMA workflow fields at all.

## No-op and alias handling

| Legacy flag | New CLI | Kind |
|---|---|---|
| `--mlma` | `mlma model` | command alias |
| `--mlma-loco` | `mlma loco` | command alias |
| `--mlma-subtract-grm <prefix>` | `--subtract-grm <prefix>` | rename |
| `--mlma-no-adj-covar` | `--no-adjust-covariates` | rename (both legacy spellings set one field) |
| `--mlma-no-preadj-covar` | `--no-adjust-covariates` | rename (both legacy spellings set one field) |
| `--bfile` / `--mbfile` | same names | rename (shared genotype slice) |
| `--grm` / `--grm-bin` / `--mgrm` / `--mgrm-bin` | same names (binary input) | rename (shared GRM-input slice) |
| `--grm-gz` / `--mgrm-gz` | `--input-format gz` | rename (shared GRM-input slice) |
| `--make-grm-inbred` | `--inbred` | rename (only read for the constructed GRM and rejected beside one; no legacy MLMA run reaches it) |
| `--pheno` / `--mpheno` / `--qcovar` / `--covar` | same names | rename (shared phenotype slice) |
| `--keep` / `--remove` / `--extract` / `--exclude` / ... | same names | rename (shared loader filters) |
| `--reml-alg` / `--reml-maxit` / `--reml-priors` / `--reml-priors-var` / `--reml-fixed-var` / `--reml-no-constrain` / `--reml-wfam` / `--reml-inv-mtd` / `--reml-diagV-adj` / `--reml-diag-mul` / `--reml-force-converge` / `--reml-allow-no-converge` / `--reml-amzvc` | `--algorithm` / `--maxit` / `--priors` / `--priors-var` / `--fixed-var` / `--no-constrain` / `--within-family` / `--inversion` / `--diag-adj` / `--diag-mul` / `--force-converge` / `--allow-no-converge` / `--amzvc` | rename (shared solver slice) |
| `--gxe`, `--update-sex`, `--grm-adj`, `--dc`, `--grm-cutoff`, `--reml-est-fix`, `--reml-est-fix-varcov`, `--reml-pred-rand`, `--cvblup`, `--reml-lrt`, `--reml-no-lrt`, `--reml-bending`, `--reml-diag-one`, `--reml-bendV`, `--prevalence`, `--gxqe`, `--reml-res-diag` | *omitted* | unsupported (disabled-option suppression, see above) |

## Differential test matrix

Every row maps a new-CLI capability to legacy behavior that existing oracle
tests already cover; the ledger references the same ctest names. All names
below exist in `ctest --show-only` today.

| New CLI capability | Legacy invocation under test | Oracle ctest |
|---|---|---|
| `model` single GRM | `--bfile ... --grm ... --mlma` | `analysis.mlma_oracle.mlma`, `workflow.mlma` |
| `model` constructed GRM (no GRM input) | `--bfile ... --mlma` | `analysis.mlma_internal_grm`, `workflow.mlma` |
| `model` GRM list with covariates | `--mgrm ... --mlma` | `analysis.mlma_matrix.mgrm_covariates` |
| `model` subtraction pair | `--mlma-subtract-grm` | `analysis.mlma_oracle.subtract`, `analysis.mlma_matrix.subtract` |
| gz GRM input | `--grm-gz ... --mlma` | `cli.typed_mlma.artifacts` |
| solver: algorithm/maxit/priors/fixed-var/inversion | `--reml-alg`, `--reml-maxit`, `--reml-priors`, `--reml-fixed-var`, `--reml-inv-mtd` | `analysis.mlma_oracle.mlma`, `cli.typed_mlma.artifacts` |
| solver: no-constrain/force-converge/allow-no-converge/wfam | `--reml-no-constrain`, `--reml-force-converge`, `--reml-allow-no-converge`, `--reml-wfam` | `cli.typed_entry.contract`, `cli.typed_mlma.artifacts` |
| covariates and `--no-adjust-covariates` | `--mlma-no-preadj-covar`, `--mlma-no-adj-covar` | `analysis.mlma_oracle.no_adjust`, `analysis.mlma_oracle.no_preadj`, `analysis.mlma_matrix.no_adjust` |
| filters and trait column | `--keep/--remove/--mpheno` | `cli.typed_mlma.artifacts` |
| `loco` default and with GRM/covariates | `--mlma-loco` | `analysis.mlma_loco_oracle`, `workflow.mlma_loco`, `analysis.mlma_matrix.loco_covariates` |
| legacy flag-value errors | `--mlma` with bad values | `cli.typed_mlma.errors` |
| implementation: parser contract | — | `cli.mlma_cli` |
| implementation: byte-identical association artifacts | the equivalent legacy invocations | `cli.typed_mlma.artifacts` |
| implementation: help/usage/runtime contract | — | `cli.typed_mlma.errors` |

The old oracle tests stay unchanged; they keep pinning the legacy surface
of the typed command tree. The implementation ctests added by
this slice:

| Implementation ctest | Pins |
|---|---|
| `cli.mlma_cli` | parser: defaults, typed mapping (constructed and read GRM modes, `--inbred`, `--subtract-grm` pairing, `--input-format`), both actions, help (exit 0), usage errors (exit 2) including the legacy triggers, the disabled-option surface and every unsupported solver field, range/NaN/Inf rejections and the cross-option conflicts |
| `cli.typed_mlma.artifacts` | byte-identical `.mlma`/`.loco.mlma` vs the equivalent legacy invocations, across constructed GRM, single GRM, gz GRM, mgrm, subtract, solver variants, covariates with `--no-adjust-covariates`, filters/`--mpheno` and the loco action, at 1 and 4 threads |
| `cli.typed_mlma.errors` | help exits 0 without a log, usage errors exit 2 without a log (missing required options, genotype/GRM input rules, subtract and format rules, unknown/legacy/unsupported options, value ranges, NaN/Inf), runtime failures exit 1 with a log |
