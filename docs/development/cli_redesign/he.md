# HE regression — new CLI specification

> **Status: implemented.** The commands specified here are shipped as
> `gcta64 he univariate ...` and `gcta64 he bivariate ...`: the typed entry
> parses the new option names with its own parser and runs
> `he_analysis::run_univariate` or `he_analysis::run_bivariate` directly,
> without a legacy argv detour, without reading PLINK genotypes and without
> the deleted `LegacyRemlOptions` layer. The typed command is the top-level
> entry and the former `next` prefix is retired; the raw `--HEreg*` flags have
> been removed from the binary. The pinned legacy reference binary (build-time
> `GCTA_LEGACY_REFERENCE`) keeps the retired spellings as the historical
> oracle of the typed differential tests, and the separate REML and MLMA
> families have their own specifications. Nothing in this file changes
> scientific behavior; the semantics described here are the existing workflow
> semantics surfaced under new names, and the typed artifacts are
> byte-identical to the equivalent reference runs. The machine readable
> companion record is the `he` family of
> `tests/cli_capability_ledger.json`, audited by
> `tests/audit_cli_capability_ledger.py`
> (`ctest -R cli.capability_ledger.audit`).

This slice covers the HE regression triggers of the legacy REML option family:
`--HEreg` becomes the univariate command and `--HEreg-bivar` the bivariate
command. The REML commands themselves are specified in `reml.md`; MLMA is
specified in `mlma.md`. The remaining REML-family triggers stay with the REML
family and are not part of this command tree.

## Command syntax

    gcta64 he univariate [options]
    gcta64 he bivariate [trait1 trait2] [options]

- The action word is positional and mandatory; option names are
  lower-kebab-case. The HE regression has no modifiers of its own in the
  legacy parser (everything beside the triggers is shared data-layer
  syntax), so the commands expose only the shared input, filter and runtime
  options.
- Both commands require `--out <prefix>` and `--pheno <file>`; a run without
  either is a usage error, not a default-output run.
- The GRM input is exactly one of `--grm <prefix>` or `--mgrm <list>`.
  Specifying both or neither is an error.
- Neither command reads PLINK genotype data: the HE regressions stream the
  binary GRM files directly, so no `--input-format` spelling exists and the
  gz GRM spellings are rejected as unknown options.

Run contract: help exits 0, parse and usage errors exit 2
before the log file is created or any data is read, and runtime analysis
failures keep the legacy diagnostics with exit 1. Successful runs write the
same artifacts as the equivalent invocation on the pinned reference, byte for byte.

## Reusable option slices

The commands reuse the typed slices declared in `include/cli/RemlOptions.h`
and `include/cli/NextOptions.h` with their CLI11 registration helpers. The
`--grm`/`--mgrm` group and the `--keep`/`--remove` filters are split out of
`add_grm_input_options` into `add_grm_file_options` and
`add_sample_filter_options`, which the REML commands keep composing in the
same order as before the extraction; the HE commands register only those two
helpers plus `add_pheno_option` (`add_mpheno_option` as well on the
univariate command). The headers never leak CLI11; the slices have no
dependency on the deleted raw-flag option layer.

- `GrmInputOptions` — reduced to the GRM file rule (`--grm` xor `--mgrm`)
  and the sample filters (`--keep`, `--remove`). The manipulation fields
  (`--input-format`, `--grm-cutoff`, `--grm-adj`, `--dc`, `--update-sex`)
  are not registered; `input_binary_` is always true and the sentinel
  fields stay at their unset defaults.
- `PhenoCovarOptions` — the required `--pheno` plus, on the univariate
  command, the `--mpheno` trait column (`add_mpheno_option`, split out of
  `add_pheno_covar_options` with the REML registration order unchanged).
  No `--qcovar`/`--covar`: the HE regressions have no covariate inputs.
- `RuntimeOptions` (`--out`, `--threads`) — shared with the other typed
  families.

## Shared options

| Option | Argument | Established behavior |
|---|---|---|
| `--grm <prefix>` | GRM file prefix | single-GRM input (binary streams); exactly one of `--grm`/`--mgrm` |
| `--mgrm <list>` | file of GRM prefixes | multi-GRM input (binary streams); exactly one of `--grm`/`--mgrm` |
| `--pheno <file>` | phenotype file | required; the analysis trait input |
| `--mpheno <n>` | integer, `>= 1` | 1-based phenotype column to analyse (univariate only; default 1) |
| `--keep <file>` | sample ID file | keep listed individuals |
| `--remove <file>` | sample ID file | remove listed individuals |
| `--out <prefix>` | output prefix | required; all artifacts derive from it |
| `--threads <n>` | integer, `[1, 1000]` | thread count; default `OMP_NUM_THREADS`, otherwise 1 |

## `he univariate` reference

Univariate HE regression on one GRM or a GRM list. Replaces the legacy
`--HEreg` trigger with its `--mpheno` modifier. The trait is column 1 of the
phenotype file by default, exactly like the bare legacy trigger; `--mpheno
<n>` (integer >= 1, the established spelling) analyses another 1-based
column. The MLMA, REML and bivariate triggers and every shared data-layer
option the workflow does not read (`--bfile`, `--input-format`,
`--grm-cutoff`, `--grm-adj`, `--dc`, `--update-sex`, `--qcovar`, `--covar`,
`--prevalence`, ...) are rejected as unknown options.

Typed config (`he_analysis::Options`):

| Field | Set by |
|---|---|
| `grm_file_` / `multi_grm_` | `--grm` / `--mgrm` (exactly one) |
| `phenotype_file_` / `selected_trait_` | `--pheno` / `--mpheno` (default 1) |
| `keep_file_` / `remove_file_` | `--keep` / `--remove` |
| `output_prefix_` | `--out` |
| `second_trait_` | always 2, unused by the univariate run |

Combination and conflict rules:

- `--grm` xor `--mgrm`; `--pheno` and `--out` are required.
- No positional arguments: any stray word after the action is a usage error.
- Unknown or legacy-spelled options (`--HEreg`, `--reml`, `--mlma`,
  `--bfile`, ...) on the command are usage errors, not warnings.

Artifacts, with `<out>` the `--out` prefix:

| Artifact | Condition |
|---|---|
| `<out>.HEreg` | every run; the HE-CP and HE-SD proportion table |

## `he bivariate <traits>` reference

Bivariate HE regression of two traits on one GRM or a GRM list. Replaces the
legacy `--HEreg-bivar` trigger. The trait pair is positional: `he bivariate`
with no positions analyses traits 1 and 2, exactly like the bare legacy
`--HEreg-bivar`; `he bivariate 3 1` analyses the columns 3 and 1. When given,
exactly two positions are accepted and both must be integers >= 1 and
different; one position, equal positions or a non-positive position is a
usage error (the legacy trigger hard-errored with the same conditions, except
that the parse abort came through the legacy exception path).

The GRM, phenotype, filter and runtime options have the same grammar, defaults
and ranges as the univariate command. `--mpheno` is not offered on the
bivariate action — the trait pair is the positional argument — and every
option outside the shared slices is rejected, including the REML solver
spellings.

Typed config (`he_analysis::Options`):

| Field | Set by |
|---|---|
| `grm_file_` / `multi_grm_` | `--grm` / `--mgrm` (exactly one) |
| `phenotype_file_` / `selected_trait_` / `second_trait_` | `--pheno` / the positional trait pair (default 1 and 2) |
| `keep_file_` / `remove_file_` | `--keep` / `--remove` |
| `output_prefix_` | `--out` |

Artifacts, with `<out>` the `--out` prefix:

| Artifact | Condition |
|---|---|
| `<out>.HEreg` | every run; the HE-CP cross-trait table |

## Preserved legacy quirks

- **K9 cross-trait correction** — the bivariate HE regression compares list
  positions, not GRM individuals, in its cross-trait diagonal correction
  (`docs/development/known_issues.md`). This is pinned legacy behavior that
  the `hereg-bivar` oracle reproduces; the new command runs the same
  `he_bivariate` workflow unchanged and the differential suite pins byte
  identity, not a fix.
- **binary GRM only** — the HE regressions read binary GRM streams directly,
  exactly as the legacy dispatch did. `--grm-bin`/`--mgrm-bin` spell the same
  binary input as `--grm`/`--mgrm` and are merged into them; the gz spellings
  (`--grm-gz`/`--mgrm-gz`) are not accepted, because a gz GRM cannot be read
  as a binary float stream.
- **multi-GRM sample counts** — a `--mgrm` list whose GRMs disagree on sample
  count still hard-errors at runtime (exit 1) with the legacy diagnostic.

## No-op and alias handling

| Legacy flag | New CLI | Kind |
|---|---|---|
| `--HEreg` | `he univariate` | command alias |
| `--HEreg-bivar` | `he bivariate <traits>` | command alias (trait pair becomes positional) |
| `--grm` / `--grm-bin` | `--grm` (binary input) | command alias (shared GRM-input role) |
| `--mgrm` / `--mgrm-bin` | `--mgrm` (binary input) | command alias (shared GRM-input role) |
| `--pheno` | `--pheno` (required) | rename (shared phenotype slice) |
| `--mpheno` | `--mpheno` | rename (shared trait column; univariate only, default 1) |
| `--keep` / `--remove` | same names | rename (shared sample filter slice) |
| `--grm-gz` / `--mgrm-gz` | *omitted* | unsupported (binary-only input) |
| `--reml`, `--reml-*`, `--mlma`, `--bfile`, ... | *omitted* | rejected as unknown |

## Differential test matrix

Every row maps a new-CLI capability to legacy behavior that existing oracle
tests already cover; the ledger references the same ctest names. All names
below exist in `ctest --show-only` today.

| New CLI capability | Legacy invocation under test | Oracle ctest |
|---|---|---|
| `univariate` default single-GRM fit | `--HEreg` | `analysis.he_matrix.regression_multigrm` |
| `univariate` `--mpheno` trait column | `--mpheno 2 ... --HEreg` | `cli.typed_he.artifacts` |
| multi-GRM list | `--mgrm ... --HEreg` | `analysis.he_matrix.regression_multigrm` |
| GRM sample-count mismatch | `--mgrm` with disagreeing GRMs | `analysis.he_matrix.grm_errors` |
| `bivariate` default and explicit/swapped trait positions | bare `--HEreg-bivar`, `--HEreg-bivar 1 2`, `--HEreg-bivar 2 1` | `analysis.he_matrix.bivar_missing`, `cli.typed_he.artifacts` |
| `bivariate` trait validation (legacy values) | `--HEreg-bivar 1`, `--HEreg-bivar 2 2`, non-numeric | `cli.typed_reml.errors` |
| `bivariate` multi-GRM list | `--mgrm ... --HEreg-bivar 1 2` | `analysis.he_matrix.bivar_multigrm` |
| bivariate missing-trait handling | all-NA trait columns | `analysis.he_matrix.bivar_errors` |
| implementation: parser contract | — | `cli.he_cli` |
| implementation: byte-identical `.HEreg` | the equivalent legacy invocations | `cli.typed_he.artifacts` |
| implementation: help/usage/runtime contract | — | `cli.typed_he.errors` |

The old oracle tests stay unchanged; they keep pinning the legacy surface
of the typed command tree. The implementation ctests added by this
slice:

| Implementation ctest | Pins |
|---|---|
| `cli.he_cli` | parser: defaults, typed mapping (including the univariate `--mpheno` column), multi-GRM resolution, trait rules on both actions (bivariate rejects `--mpheno`), help (exit 0), usage errors (exit 2) including the legacy spellings and every unsupported option |
| `cli.typed_he.artifacts` | byte-identical `.HEreg` vs the equivalent legacy invocations, across univariate (default, `--mpheno 2`, threads, multi-GRM, keep/remove) and bivariate (default, explicit and swapped traits, multi-GRM, keep/remove) scenarios |
| `cli.typed_he.errors` | help exits 0 without a log, usage errors exit 2 without a log (missing required options, both GRM inputs, unknown/legacy/unsupported options, `--mpheno` rules on both actions, trait rules, thread and file checks), runtime failures exit 1 with a log |

MLMA is implemented as the `mlma` family (see [MLMA](mlma.md)); the remaining
REML-family triggers are covered by [REML](reml.md).
