# GRM build — new CLI specification

> **Status: migration — only the core build command is implemented.** The
> command specified here is shipped as `gcta64 grm build ...`: the
> typed entry parses the new option names with its own
> parser and runs the same `GRMConstructionWorkflow` directly. The target
> syntax stays the one documented below; since the Phase-1 entry
> switch the typed command is the top-level entry and the former `next`
> prefix is retired.
> The legacy raw flags keep the legacy parser, diagnostics and
> byte-identical behavior of the reference binary,
> and the separate v2 GRM path of the bare `--make-grm` trigger is specified
> by the separate [GRM v2 family](grm_v2.md).
> Nothing in this file changes scientific behavior; the semantics described
> here are the existing construction semantics surfaced under new names, and
> the new-CLI artifacts are byte-identical to the equivalent legacy runs. The
> machine readable companion record is the `grm_build` family of
> `tests/cli_capability_ledger.json`, audited by
> `tests/audit_cli_capability_ledger.py`
> (`ctest -R cli.capability_ledger.audit`).

This is the second slice of the approved CLI redesign. It covers the GRM
construction action only. The core GRM input and manipulation operations are
specified separately in [GRM input operations](grm_input.md). The v2
partition and sparse-construction capabilities, deferred when this slice
shipped, are now implemented by the separate [GRM v2 family](grm_v2.md)
(`gcta64 grm build --part/--sparse-cutoff`); REML/MLMA and the post-migration
subcommand spelling are independent families.

## Command syntax

    gcta64 grm build [options]

- The action word `build` is positional and mandatory; option names are
  lower-kebab-case.
- The run requires `--out <prefix>`; a run without it is a usage error, not a
  default-output run.
- The input is exactly one of `--bfile <prefix>` or `--mbfile <list>`.
  Specifying both or neither is an error.

Migration-period run contract: help exits 0, parse and usage errors exit 2
before the log file is created or any data is read, and runtime analysis
failures keep the legacy diagnostics with exit 1. Successful runs write the
same artifacts as the equivalent legacy invocation, byte for byte.

## Shared options

These established domain names are kept unchanged and are accepted by
`grm build`. Their argument grammar, validation and filtering semantics are
the existing shared data-layer semantics, carried over as is:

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
| `--update-sex <file>` | sex file | set sample sexes from file (needed for `--xchr`) |
| `--out <prefix>` | output prefix | required; all artifacts derive from it |
| `--threads <n>` | integer, `[1, 1000]` | thread count; default `OMP_NUM_THREADS`, otherwise 1 |

`--update-sex` is currently exposed by this family only; the other typed
families keep their previous option surface unchanged.

## `grm build` reference

Builds the genetic relationship matrix (or the dominance, X-chromosome or
inbred variants) from the loaded genotypes. Replaces the legacy construction
triggers `--make-grm`/`--make-grm-v1`/`--make-grm-bin`/`--make-grm-gz`,
`--make-grm-alg`, `--make-grm-f3`, `--make-grm-d-v1`/`-d-bin`/`-d-gz`,
`--dominance`, `--make-grm-xchr`/`-xchr-bin`/`-xchr-gz`,
`--make-grm-inbred`/`-inbred-bin`/`-inbred-gz`, plus the `--sub-popu` and
`--rm-high-ld` construction modifiers.

| Option | Type / range | Default | Typed config (`GRMConstructionWorkflow::Options`) |
|---|---|---|---|
| `--algorithm <a>` | `0` \| `1` | `0` | `method_` (0 VanRaden, 1 Yang et al.) |
| `--dominance` | flag | off | `dominance_` |
| `--xchr` | flag | off | `xchr_` |
| `--inbred` | flag | off | `inbred_` |
| `--f3-diagonal` | flag | off | `diagonal_f3_` |
| `--output-format <f>` | `binary` \| `gz` | `binary` | `output_binary_` = (format == binary) |
| `--subpopulation-file <file>` | file | unset | `subpopulation_file_`; empty standardizes on the whole sample |
| `--rm-high-ld <x>` | real, `(0, 1)` exclusive | unset | the shared `GenotypeData` construction cutoff, exactly like the legacy invocation |

`association_only_` stays false and every other workflow field keeps its
scientific default; the actual-genotypes behavior of the construction path is
unchanged.

Combination and conflict rules:

- `--bfile` xor `--mbfile`; `--out` required.
- `--xchr` and `--dominance` are mutually exclusive. The legacy path
  hard-errored at runtime ("unable to calculate the GRM for dominance effect
  for the X chromosome."); the new CLI rejects the combination at parse time.
- `--f3-diagonal` combines with `--output-format`. The legacy trigger order
  decided the writer (gz-then-`--make-grm-f3` ended binary,
  f3-then-`--make-grm-gz` ended gz); the new CLI removes the order dependence
  by giving each order its explicit command: `--f3-diagonal` keeps the binary
  writer and `--f3-diagonal --output-format gz` selects the gzip writer.
- `--dominance` without `--xchr` is valid and writes the `.d.grm` artifact
  set, like `--make-grm-d-v1`/`-d-bin`/`-d-gz`.
- `--subpopulation-file` standardizes within subpopulations for algorithm 0
  only, exactly as in the legacy construction path; algorithm 1 keeps the
  whole-sample standardization.
- Unknown or legacy-spelled options (`--make-grm-v1`, `--sub-popu`, ...) on
  `grm build` are usage errors, not warnings.

Artifacts, with `<out>` the `--out` prefix:

| Variant | Artifacts |
|---|---|
| default binary | `<out>.grm.bin`, `<out>.grm.N.bin`, `<out>.grm.id` |
| `--output-format gz` (with or without `--f3-diagonal`) | `<out>.grm.gz`, `<out>.grm.id` |
| `--dominance` | the same set with the `.grm` stem replaced by `.d.grm` |

## Typed config mapping

All new CLI options map onto the existing `GRMConstructionWorkflow::Options`
fields and the shared `GenotypeData` state; no analysis-layer types are added:

| Field | Set by |
|---|---|
| `method_` | `--algorithm` |
| `dominance_` | `--dominance` |
| `xchr_` | `--xchr` |
| `inbred_` | `--inbred` |
| `output_binary_` | `--output-format` |
| `diagonal_f3_` | `--f3-diagonal` |
| `subpopulation_file_` | `--subpopulation-file` |
| `association_only_` | not exposed; always false |
| `GenotypeData` cutoff | `--rm-high-ld` (unset −1) |
| chromosome selection | `--chr`/`--autosome` like the legacy validation; `--xchr` selects chromosome X afterwards |

## No-op and alias handling

| Legacy flag | New CLI | Kind |
|---|---|---|
| `--make-grm` | `grm build` | command alias (dual-registered v2 trigger: given alone it still dispatches to the v2 path) |
| `--make-grm-v1` / `--make-grm-bin` | `grm build` | command alias (legacy-only spellings, the byte oracle) |
| `--make-grm-gz` | `grm build --output-format gz` | composed |
| `--make-grm-alg <0\|1>` | `grm build --algorithm <0\|1>` | rename |
| `--make-grm-f3` | `grm build --f3-diagonal` | rename (the gz-then-f3 legacy order, binary writer) |
| `--make-grm-d-v1` / `--make-grm-d-bin` | `grm build --dominance` | composed |
| `--make-grm-d-gz` | `grm build --dominance --output-format gz` | composed |
| `--dominance` | `grm build --dominance` | rename (construction role only) |
| `--make-grm-xchr` / `--make-grm-xchr-bin` | `grm build --xchr` | composed |
| `--make-grm-xchr-gz` | `grm build --xchr --output-format gz` | composed |
| `--make-grm-inbred` / `--make-grm-inbred-bin` | `grm build --inbred` | composed |
| `--make-grm-inbred-gz` | `grm build --inbred --output-format gz` | composed |
| `--sub-popu <file>` | `grm build --subpopulation-file <file>` | rename |
| `--rm-high-ld <x>` | `grm build --rm-high-ld <x>` | rename, same range |

The bare `--make-grm`, `--make-grm-xchr` and `--make-grm-alg` triggers are
dual-registered v2 flags: given alone (or with other v2 flags) they dispatch
to the separate v2 BLAS implementation of the `GRM` module. That path is not
a byte oracle of this family; it is surfaced under new names by the [GRM v2
family](grm_v2.md), whose differentials use these raw v2 triggers as the old
side. The GRM input and manipulation
roles are covered by [GRM input operations](grm_input.md); `grm build` remains
construction from `--bfile`/`--mbfile` input only, and `--make-grm` given
together with a GRM input keeps its legacy conversion or manipulation meaning.

## Explicit changes to legacy quirks

The new CLI does not reproduce legacy quirks bug-for-bug; each is recorded in
the ledger:

- **xchr + dominance** — legacy hard-errored at runtime with exit 1 after the
  log opened. New CLI: parse-time rejection with exit 2 and no log.
- **f3 + gz** — legacy output format depended on trigger order: the
  gz-then-f3 order ended on the binary writer, the f3-then-gz order on the
  gzip writer. Both are valid capabilities; the new CLI expresses them as two
  explicit commands (`--f3-diagonal` and `--f3-diagonal --output-format gz`)
  instead of an order-dependent trigger interplay, with a differential
  equivalence for each order.
- **sub-popu + algorithm 1** — legacy (and the new CLI, through the same
  workflow) silently standardizes algorithm 1 on the whole sample. Kept as
  scientific behavior, documented, not rejected.
- **bare trigger dual registration** — bare `--make-grm` remains a v2
  trigger; the new command's equivalence chain uses the legacy-only
  spellings.
- **dosage inputs** — legacy rejected dominance on dosage data after reading
  it; the new input rule (`--bfile` xor `--mbfile` only) makes the
  combination impossible to express.
- **`--rm-high-ld` range** — legacy accepted the value with a (0, 1) check at
  parse time; the new CLI enforces the same range and additionally rejects
  NaN/Inf spellings.

## Differential test matrix

Every row maps a new-CLI capability to legacy behavior that existing oracle
tests already cover; the ledger references the same ctest names. All names
below exist in `ctest --show-only` today.

| New CLI capability | Legacy invocation under test | Oracle ctest |
|---|---|---|
| `build` binary (default, `-v1`/`-bin` spellings) | `--make-grm-v1` / `--make-grm-bin` | `grm.standard`, `cli.legacy_commands.make-grm-formats` |
| `--algorithm 1` | `--make-grm-alg 1` | `grm.weighted`, `cli.legacy_commands.make-grm-formats` |
| missing values, marker counts | same triggers on missing-data fixtures | `grm.missing` |
| thread invariance | same triggers at 1/4 threads | `grm.threads` |
| `--output-format gz` | `--make-grm-gz` | `cli.legacy_commands.make-grm-formats` |
| `--dominance` (+ `.d.grm` set) | `--make-grm-d-bin` / `-d-v1` / `--dominance` | `grm.dominance`, `cli.legacy_commands.make-grm-d-formats` |
| `--xchr` (+ `--update-sex`) | `--make-grm-xchr-bin` | `grm.xchr`, `cli.legacy_commands.make-grm-xchr-formats` |
| `--inbred` | `--make-grm-inbred-bin` | `cli.legacy_commands.make-grm-inbred-formats` |
| `--f3-diagonal` | `--make-grm-f3`, and both f3+gz orders | `cli.legacy_commands.make-grm-formats` |
| `--subpopulation-file` | `--sub-popu` | `grm.subpopulation`, `workflow.fst` |
| shared filters (`--extract`, `--maf`, `--mbfile`, `--autosome`) | same flags with `--make-grm-v1` | `grm.keep_remove`, `format.mbfile` |
| option validation (legacy values) | invalid `--make-grm-alg`/`--rm-high-ld` | `cli.flag_error.grm` |
| implementation: parser contract | — | `cli.grm_cli` |
| implementation: byte-identical artifacts | non-v2 triggers | `cli.next_grm.artifacts` |
| implementation: help/usage/runtime contract | — | `cli.next_grm.errors` |

The old oracle tests stay unchanged; they keep pinning the legacy surface
that the migration period preserves. The implementation ctests added by this
slice:

| Implementation ctest | Pins |
|---|---|
| `cli.grm_cli` | parser: defaults, typed mapping, shared options (both f3+gz spellings included), help (exit 0), usage errors (exit 2) |
| `cli.next_grm.artifacts` | byte-identical `grm.bin`/`grm.N.bin`/`grm.id`/`grm.gz` artifacts vs the equivalent non-v2 legacy invocations, across algorithm 0/1, gz, dominance, xchr, inbred, f3 (both f3+gz legacy orders), shared filters, subpopulation, rm-high-ld, and 1/4-thread scenarios |
| `cli.next_grm.errors` | help exits 0 without a log, usage errors exit 2 without a log, unknown/legacy options rejected, runtime failures exit 1 with a log |
