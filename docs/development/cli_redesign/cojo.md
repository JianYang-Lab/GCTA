# COJO — new CLI specification

> **Status: implemented for the migration period.** The command tree specified
> here is shipped as `gcta64 next cojo select|joint|cond|sblup ...`: the
> migration-period entry point parses the new option names with its own parser
> and runs the same `COJOWorkflow` directly. The target syntax stays the one
> documented below; during the migration it is reached through the `next`
> prefix. Every invocation without `next` keeps the legacy parser, diagnostics
> and raw flags byte-identical to the reference binary — `cojo select ...`
> without `next` still translates to the legacy `--cojo-slct` path. Nothing in
> this file changes scientific behavior; the analysis semantics described here
> are the existing `COJOWorkflow` semantics surfaced under new names, and the
> new-CLI artifacts are byte-identical to the equivalent legacy runs. The
> machine readable companion record is `tests/cli_capability_ledger.json`,
> audited by `tests/audit_cli_capability_ledger.py`
> (`ctest -R cli.capability_ledger.audit`).

This is the first slice of the approved CLI redesign. It covers the four COJO
actions only; every other analysis keeps its current interface until its own
slice is specified.

## Command syntax

    gcta64 next cojo select [options]
    gcta64 next cojo joint [options]
    gcta64 next cojo cond <snp-list> [options]
    gcta64 next cojo sblup <lambda> [options]

(The target post-migration spelling is `gcta64 cojo <action> [options]`; the
`next` prefix marks the migration-period entry point.)

- The action word is positional and mandatory; option names are
  lower-kebab-case.
- Every action requires `--out <prefix>` and `--summary-file <file>`; a run
  without either is a usage error, not a default-output run.
- The input is exactly one of `--bfile <prefix>` or `--mbfile <list>`.
  Specifying both or neither is an error.
- `cond` and `sblup` take one positional argument each (the conditional SNP
  list file, the SBLUP lambda); `select` and `joint` take none.

Migration-period run contract: help exits 0, parse and usage errors exit 2
before the log file is created or any data is read, and runtime analysis
failures keep the legacy diagnostics with exit 1. Successful runs write the
same artifacts as the equivalent legacy invocation, byte for byte.

## Shared options (first slice)

These established domain names are kept unchanged and are accepted by all four
actions. Their argument grammar, validation and filtering semantics are the
existing shared data-layer semantics, carried over as is.

| Option | Argument | Established behavior |
|---|---|---|
| `--bfile <prefix>` | PLINK binary prefix | genotype input; exactly one of `--bfile`/`--mbfile` |
| `--mbfile <list>` | file of bfile prefixes | genotype input; exactly one of `--bfile`/`--mbfile` |
| `--keep <file>` | sample ID file | keep listed individuals |
| `--remove <file>` | sample ID file | remove listed individuals |
| `--extract <file>` | SNP ID file | keep listed SNPs |
| `--exclude <file>` | SNP ID file | remove listed SNPs |
| `--chr <chr>` | chromosome number | restrict to one chromosome |
| `--autosome` | flag | restrict to autosomes |
| `--maf <x>` | real, `[0, 0.5]` | drop SNPs below the MAF threshold |
| `--max-maf <x>` | real, `> 0` | drop SNPs above the MAF threshold |
| `--update-ref-allele <file>` | allele file | set reference alleles from file |
| `--update-freq <file>` | frequency file | set allele frequencies from file |
| `--out <prefix>` | output prefix | required; all artifacts derive from it |
| `--threads <n>` | integer, `[1, 1000]` | thread count; default `OMP_NUM_THREADS`, otherwise 1 |

`--threads` must be an integer in `[1, 1000]`, the same range the legacy
`--threads` option validates; the default stays "take
`OMP_NUM_THREADS` from the environment, otherwise 1". The separate legacy
`--thread-num` spelling is not carried into the new CLI.

## Action reference

### `cojo select`

Stepwise, forward or backward COJO model selection, followed by the joint
analysis of the selected signals. Replaces `--cojo-slct`, `--cojo-stepwise`,
`--cojo-forward`, `--cojo-backward` and `--cojo-top-SNPs`.

| Option | Type / range | Default | Typed config (`COJOWorkflow::Options`) |
|---|---|---|---|
| `--method <m>` | `stepwise` \| `forward` \| `backward` | `stepwise` | `selection_algorithm_` = 0 / 1 / 2 |
| `--top-snps <n>` | integer, `[1, 10000]`; stepwise/forward only | unset | `top_snps_` = n |
| `--p-cutoff <p>` | real, `(0, 0.05]` for stepwise/forward; `(0, 1]` for backward | `5e-8` | `p_cutoff_` |
| `--collinearity <c>` | real, `[0.01, 0.99]` | `0.9` | `collinearity_` |
| `--window-kb <kb>` | integer, `[100, 100000]` | `10000` | `window_size_` = kb × 1000 (bp) |
| `--conditional-output-p <p>` | real, `[0, 1]` | unset (no filter) | `conditional_output_threshold_` |
| `--genomic-control <v>` | `auto` \| real `[1, 10]` | unset (off) | `genomic_control_` = true, `genomic_control_value_` = −1 (auto) or the value |

- `--top-snps` and `--p-cutoff` are mutually exclusive. The legacy
  `--cojo-top-SNPs` silently forced the working p cutoff to 0.5; in the new CLI
  that behavior is the reason for the mutual exclusion, and the workflow keeps
  forcing `p_cutoff_ = 0.5` internally when `top_snps_ >= 0`.
- `--top-snps` is valid only for `stepwise` and `forward`. Legacy
  `--cojo-backward --cojo-top-SNPs <n>` ignored the count but forced p to 0.5;
  its explicit equivalent is `cojo select --method backward --p-cutoff 0.5`.
- `--conditional-output-p` restricts the `.cma.cojo` output. Only `stepwise`
  and `forward` produce a `.cma.cojo`; passing the option together with
  `--method backward` (or with `cojo joint`) is rejected instead of being
  silently ignored.

Artifacts: `<out>.jma.cojo`, `<out>.ldr.cojo`; additionally `<out>.cma.cojo`
for `stepwise` and `forward` only.

Legacy equivalent: `--bfile/--mbfile ... --cojo-file <f> --cojo-slct` and its
trigger variants, with the modifiers renamed per the table below.

### `cojo joint`

Joint analysis of all SNPs in the summary file, without model selection.
Replaces `--cojo-joint`.

| Option | Type / range | Default | Typed config |
|---|---|---|---|
| `--window-kb <kb>` | integer, `[100, 100000]` | `10000` | `window_size_` = kb × 1000 |
| `--collinearity <c>` | real, `[0.01, 0.99]` | `0.9` | `collinearity_` |
| `--genomic-control <v>` | `auto` \| real `[1, 10]` | unset (off) | `genomic_control_` / `genomic_control_value_` |

`cojo joint` sets `operation_ = Operation::Select` with `joint_only_ = true`.
`--p-cutoff`, `--top-snps`, `--method` and `--conditional-output-p` are not
accepted: joint analysis uses all SNPs rather than a separate selection step.
Legacy `joint + backward` is expressed as `select --method backward`; the other
selection-only modifiers had no effect on a joint-only run.

Artifacts: `<out>.jma.cojo`, `<out>.ldr.cojo`. No `.cma.cojo`.

### `cojo cond <snp-list>`

Single-SNP association conditional on the given SNP list. Replaces
`--cojo-cond <file>`; the list file becomes the positional argument.

| Option | Type / range | Default | Typed config |
|---|---|---|---|
| `--window-kb <kb>` | integer, `[100, 100000]` | `10000` | `window_size_` = kb × 1000 |
| `--collinearity <c>` | real, `[0.01, 0.99]` | `0.9` | `collinearity_` |
| `--conditional-output-p <p>` | real, `[0, 1]` | unset (no filter) | `conditional_output_threshold_` |
| `--genomic-control <v>` | `auto` \| real `[1, 10]` | unset (off) | `genomic_control_` / `genomic_control_value_` |

`--p-cutoff`, `--top-snps` and `--method` are not accepted: the conditional
analysis has no selection step, so they had no effect in the legacy path.

Artifacts: `<out>.given.cojo` (the summary statistics of the given SNPs) and
`<out>.cma.cojo` (the conditional results).

### `cojo sblup <lambda>`

SBLUP effect estimation. Replaces `--cojo-sblup <lambda>`; lambda becomes the
positional argument.

| Argument/option | Type / range | Default | Typed config |
|---|---|---|---|
| `<lambda>` | real, `>= 0` | required | `sblup_lambda_` |
| `--window-kb <kb>` | integer, `[100, 100000]` | `10000` | `window_size_` = kb × 1000 |

Genomic control, collinearity, the p cutoff and the conditional output
threshold had no effect on the legacy SBLUP path (`--cojo-gc` was hard-dropped,
`--cojo-collinear`/`--cojo-p`/`--restrict-output-pC` were never read), so the
new command does not offer them. `operation_ = Operation::Sblup`.

Artifacts: `<out>.sblup.cojo` (SNP, allele, marginal beta, SBLUP effect).

## Typed config mapping

All new CLI options map onto the existing `COJOWorkflow::Options` fields; no
analysis-layer types are added. Fields not listed stay at their defaults:

| `COJOWorkflow::Options` field | Set by |
|---|---|
| `operation_` | `select`/`joint` → `Select`; `cond` → `Conditional`; `sblup` → `Sblup` |
| `summary_file_` | `--summary-file` (all actions) |
| `given_snplist_file_` | `cond <snp-list>` positional |
| `window_size_` | `--window-kb` × 1000 |
| `p_cutoff_` | `--p-cutoff`; forced to 0.5 by the workflow when `top_snps_ >= 0` |
| `collinearity_` | `--collinearity` |
| `top_snps_` | `--top-snps` (`select` only) |
| `joint_only_` | true for `cojo joint` |
| `genomic_control_` / `genomic_control_value_` | `--genomic-control` (auto → −1) |
| `selection_algorithm_` | `--method`: stepwise 0, forward 1, backward 2 |
| `conditional_output_threshold_` | `--conditional-output-p` (unset → −1) |
| `sblup_lambda_` | `sblup <lambda>` positional |
| `frequency_threshold_` | not exposed; fixed at 0.2 (legacy `FREQ_THRESH`) |
| `actual_genotypes_` | not exposed; always false (`--cojo-actual-geno` was a no-op) |

## Primary artifacts and side effects

| Action | Artifacts |
|---|---|
| `select` (stepwise/forward) | `.jma.cojo`, `.ldr.cojo`, `.cma.cojo` |
| `select --method backward` | `.jma.cojo`, `.ldr.cojo` |
| `joint` | `.jma.cojo`, `.ldr.cojo` |
| `cond` | `.given.cojo`, `.cma.cojo` |
| `sblup` | `.sblup.cojo` |

Conditional QC side effects, for every action: when summary-statistics QC finds
allele mismatches it writes `<out>.badsnps`; when reference-vs-summary allele
frequency differences exceed the 0.2 threshold it writes `<out>.freq.badsnps`.
Both are written only when such SNPs exist.

No-signal side effect: `select` with `stepwise`/`forward` that selects no SNP
logs "No SNPs have been selected." and returns early — `.jma.cojo`,
`.ldr.cojo` and `.cma.cojo` are **not** written for that run. This legacy side
effect is kept and must be recorded by any test that exercises it.

## No-op and alias handling

| Legacy flag | New CLI | Kind |
|---|---|---|
| `--cojo-file <f>` | `--summary-file <f>` | rename |
| `--cojo-slct` | `cojo select` (default `--method stepwise`) | command alias |
| `--cojo-stepwise` | `cojo select --method stepwise` | command alias |
| `--cojo-forward` | `cojo select --method forward` | command alias |
| `--cojo-backward` | `cojo select --method backward` | command alias |
| `--cojo-top-SNPs <n>` | `select --top-snps <n>` | rename + mutual exclusion with `--p-cutoff` |
| `--cojo-p <p>` | `--p-cutoff <p>` | rename |
| `--cojo-collinear <c>` | `--collinearity <c>` | rename |
| `--cojo-wind <kb>` | `--window-kb <kb>` | rename + enforced lower bound |
| `--cojo-gc [v]` | `--genomic-control auto\|<v>` | rename (`auto` spelling for no value) |
| `--restrict-output-pC <p>` | `--conditional-output-p <p>` | rename + explicit range `[0, 1]` |
| `--cojo-joint` | `cojo joint` | command alias |
| `--cojo-cond <f>` | `cojo cond <f>` | command alias, positional |
| `--cojo-sblup <lambda>` | `cojo sblup <lambda>` | command alias, positional |
| `--cojo-actual-geno` | *omitted* | no-op |

`--cojo-actual-geno` is a legacy no-op: the option parser hard-forces the flag
off and only prints the deprecation line. The new CLI drops it; it is not an
option of any action and its absence is not a behavior change.

## Explicit changes to legacy quirks

The new CLI does not reproduce legacy trigger precedence or ignored
combinations bug-for-bug. Ambiguity is removed by construction: one action per
command, mutually exclusive options, and options that had no effect are not
exposed. The ledger records each of these explicitly:

- **joint + cond** — legacy ran selection/joint first and silently ignored the
  conditional SNP list. New CLI: separate actions; `cond` ignores nothing.
- **cond + sblup** — legacy ran conditional first and silently ignored
  `--cojo-sblup`. New CLI: separate actions.
- **top-snps + p** — legacy let `--cojo-top-SNPs` silently override `--cojo-p`
  with 0.5. New CLI: mutually exclusive.
- **top-snps + backward** — legacy ignored the count but still forced p to
  0.5. New CLI: reject the meaningless count and express the same analysis as
  `cojo select --method backward --p-cutoff 0.5`; backward therefore accepts
  the wider p range `(0, 1]`.
- **joint + backward** — legacy `--cojo-joint --cojo-backward` ran backward
  selection over all summary SNPs and wrote only the joint artifacts; the
  equivalent new invocation is `cojo select --method backward`.
- **restrict-output-p with sblup/joint** — the threshold only feeds
  `.cma.cojo` writing, which those paths never do. New CLI: option not offered
  on those actions (and rejected for `select --method backward`).
- **genomic control with sblup** — legacy hard-dropped GC for SBLUP (and never
  read collinearity or the p cutoff for it). New CLI: `sblup` does not offer
  the option.
- **`--cojo-wind` lower bound** — legacy only rejected values above 100000 kb
  (its message claimed a 100 kb minimum without enforcing it). New CLI:
  `[100, 100000]` enforced on both ends.
- **`--restrict-output-pC` range** — legacy accepted any real value. New CLI:
  `[0, 1]`.
- **dosage inputs** — legacy rejected `--cojo-*` combined with dosage input
  files only after reading them; the new input rule (`--bfile` xor `--mbfile`
  only) makes the combination impossible to express.

## Combination and conflict rules

- `--bfile` xor `--mbfile`; neither is an error, both are an error.
- `--summary-file` and `--out` are required on every action.
- `select`: `--top-snps` xor `--p-cutoff`; `--method` only on `select`;
  `--top-snps` and `--conditional-output-p` are rejected with
  `--method backward`; p is limited to `(0, 0.05]` for stepwise/forward and
  `(0, 1]` for backward.
- `joint`: no positional; rejects `--p-cutoff`, `--top-snps`, `--method`,
  `--conditional-output-p`.
- `cond`: positional `<snp-list>`; rejects `--p-cutoff`, `--top-snps`,
  `--method`.
- `sblup`: positional `<lambda>`; accepts only `--window-kb` beyond the shared
  slice.
- Unknown COJO options on an action that does not list them are usage errors,
  not warnings.

## Differential test matrix

Every row maps a new-CLI capability to legacy behavior that existing oracle
tests already cover; the ledger references the same ctest names. All names
below exist in `ctest --show-only` today. New-CLI executions are added by
later slices; this slice records the oracle surface only.

| New CLI capability | Legacy invocation under test | Oracle ctest |
|---|---|---|
| `select` stepwise (default) | `--cojo-slct` / `--cojo-stepwise` | `analysis.cojo_matrix.select`, `cli.legacy_commands.cojo-select` |
| `select --method forward` | `--cojo-forward` | `analysis.cojo_matrix.forward`, `cli.legacy_commands.cojo-select` |
| `select --method backward` | `--cojo-backward` | `analysis.cojo_matrix.backward`, `cli.legacy_commands.cojo-select` |
| `select --top-snps` (+ forced p=0.5) | `--cojo-top-SNPs` | `analysis.cojo_matrix.top_snps`, `cli.legacy_commands.cojo-select` |
| `select` no signal (no artifacts) | `--cojo-slct --cojo-p 1e-5` | `analysis.cojo_matrix.no_signal` |
| `select/joint --genomic-control` | `--cojo-gc` / `--cojo-gc 2.0` | `analysis.cojo_matrix.genomic_control` |
| `joint` | `--cojo-joint` | `analysis.cojo_matrix.joint_only`, `workflow.cojo_joint` |
| `cond` (+ given/cma artifacts, restrict) | `--cojo-cond` (+ `--restrict-output-pC`) | `analysis.cojo_matrix.conditional`, `cli.legacy_commands.cojo-cond` |
| `sblup` (+ monomorphic error) | `--cojo-sblup 0.05` | `analysis.cojo_matrix.sblup`, `cli.legacy_commands.cojo-sblup` |
| analysis primitives (stepwise entry, backward elimination, conditional, joint math) | unit-level oracle | `analysis.cojo` |
| error paths (too many SNPs, empty/unknown given list) | legacy combinations | `analysis.cojo_matrix.errors` |
| output-write failures per artifact | blocked output files | `analysis.cojo_matrix.output_errors` |
| option validation | invalid values | `cli.flag_error.cojo` |
| dosage + cojo rejection | `--dosage` + `--cojo-sblup` | `error.dosage_cojo_sblup` |
| modifier equivalence (1/4 threads) | `--cojo-collinear`, `--cojo-wind`, `--cojo-gc`, `--cojo-actual-geno`, `--restrict-output-pC` | `cli.legacy_commands.cojo-select` |

`cli.legacy_commands.cojo-select`, `cli.legacy_commands.cojo-cond` and
`cli.legacy_commands.cojo-sblup` are differential scenarios against the pinned
reference binary; `analysis.cojo_matrix.*` and `analysis.cojo` are independent
in-repo oracles. The implementation slice adds the new-CLI executions and the
ledger's `implementation_tests` now lists them:

| Implementation ctest | Pins |
|---|---|
| `cli.cojo_cli` | parser: defaults, typed mapping, shared options, help (exit 0), usage errors (exit 2) |
| `cli.next_cojo.artifacts` | byte-identical primary artifacts vs the equivalent legacy invocations, including the direct `--cojo-backward --cojo-top-SNPs n` vs `select --method backward --p-cutoff 0.5` and `--cojo-joint --cojo-backward` vs `select --method backward` equivalences, plus the no-signal side effect |
| `cli.next_cojo.errors` | help exits 0 without a log, usage errors exit 2 without a log, unknown options per action, runtime failures exit 1 |

The old oracle tests stay unchanged; they keep pinning the legacy surface that
the migration period preserves.
