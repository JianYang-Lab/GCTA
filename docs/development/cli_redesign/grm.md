# GRM build — new CLI specification

> **Status: implemented.** The command specified here is shipped as
> `gcta64 grm build ...`: the typed entry parses the new option names with its
> own parser and runs the same `GRMConstructionWorkflow` directly, or the v2
> BLAS builder for BGEN/PGEN input and the `--part`/`--sparse-cutoff`
> modifiers. The typed command is the top-level entry and the former `next`
> prefix is retired; the raw `--make-grm*` construction triggers have been
> removed from the binary. The pinned legacy reference binary (build-time
> `GCTA_LEGACY_REFERENCE`) keeps the retired spellings as the historical
> oracle of the typed differential tests; the v2 construction path is
> specified by the separate [GRM v2 family](grm_v2.md). Nothing in this file
> changes scientific behavior; the semantics described here are the existing
> construction semantics surfaced under new names, and the typed artifacts are
> byte-identical to the equivalent reference runs. The machine readable
> companion record is the `grm_build` family of
> `tests/cli_capability_ledger.json`, audited by
> `tests/audit_cli_capability_ledger.py`
> (`ctest -R cli.capability_ledger.audit`).

This is the second slice of the approved CLI redesign. It covers the GRM
construction action only. The core GRM input and manipulation operations are
specified separately in [GRM input operations](grm_input.md). The v2
partition and sparse-construction capabilities, deferred when this slice
shipped, are now implemented by the separate [GRM v2 family](grm_v2.md)
(`gcta64 grm build --part/--sparse-cutoff`); REML/MLMA and the later
subcommand spelling are independent families.

## Command syntax

    gcta64 grm build [options]

- The action word `build` is positional and mandatory; option names are
  lower-kebab-case.
- The run requires `--out <prefix>`; a run without it is a usage error, not a
  default-output run.
- The input is exactly one genotype source: `--bfile <prefix>`,
  `--mbfile <list>`, one of the MACH/BEAGLE dosage pairs (`--dosage-mach
  <dose> <info>`, `--dosage-mach-gz <dose> <info>`, `--dosage-beagle
  <dose> <info>`), `--bgen <file>`/`--mbgen <list>` together with `--sample
  <file>`, or one of `--pfile <prefix>`, `--bpfile <prefix>`, `--mpfile
  <list>` and `--mbpfile <list>`. Specifying more than one source is an
  error. PLINK and dosage inputs run `GRMConstructionWorkflow` (the legacy
  construction path); BGEN and PGEN inputs, and any `--part`/`--sparse-cutoff`
  modifier, run the v2 BLAS builder described in [GRM v2](grm_v2.md).

Run contract: help exits 0, parse and usage errors exit 2
before the log file is created or any data is read, and runtime analysis
failures keep the legacy diagnostics with exit 1. Successful runs write the
same artifacts as the equivalent reference invocation, byte for byte.

## Shared options

These established domain names are kept unchanged and are accepted by
`grm build`. Their argument grammar, validation and filtering semantics are
the existing shared data-layer semantics, carried over as is:

| Option | Argument | Established behavior |
|---|---|---|
| `--bfile <prefix>` | PLINK binary prefix | genotype input; exactly one source |
| `--mbfile <list>` | file of bfile prefixes | genotype input; exactly one source |
| `--dosage-mach <dose> <info>` | MACH dosage and information files | genotype input; exactly one source |
| `--dosage-mach-gz <dose> <info>` | gzip MACH dosage and information files | genotype input; exactly one source |
| `--dosage-beagle <dose> <info>` | BEAGLE dosage and information files | genotype input; exactly one source |
| `--bgen <file>` / `--mbgen <list>` | BGEN file or list of prefixes | v2 input; requires `--sample` |
| `--pfile <prefix>` / `--bpfile <prefix>` | PGEN filesets with PVAR/PSAM or BIM/FAM companions | v2 input; exactly one source |
| `--mpfile <list>` / `--mbpfile <list>` | lists of PGEN prefixes | v2 input; exactly one source |
| `--sample <file>` | sample information file | required with `--bgen`/`--mbgen`; has no role with the other sources |
| `--keep <file>` | sample ID file | keep listed individuals |
| `--remove <file>` | sample ID file | remove listed individuals |
| `--extract <file>` | SNP ID file | keep listed SNPs |
| `--exclude <file>` | SNP ID file | remove listed SNPs |
| `--chr <chr>` | chromosome number | restrict to one chromosome |
| `--autosome` | flag | restrict to autosomes |
| `--maf <x>` | real, `[0, 0.5]` | drop SNPs below the MAF threshold |
| `--max-maf <x>` | real, `(0, 0.5]` | drop SNPs above the MAF threshold |
| `--update-ref-allele <file>` | allele file | set reference alleles from file |
| `--update-freq <file>` | frequency file | set allele frequencies from file |
| `--update-sex <file>` | sex file | set sample sexes from file (needed for `--xchr`) |
| `--imput-rsq <x>` | real, `[0, 1]` | imputation-r² filter read by the dosage loaders |
| `--update-imput-rsq <file>` | imputation-r² file | imputation-r² update read by the dosage loaders |
| `--out <prefix>` | output prefix | required; all artifacts derive from it |
| `--threads <n>` | integer, `[1, 1000]` | thread count; default `OMP_NUM_THREADS`, otherwise 1 |

`--update-sex` is exposed by the families that need per-sample sex (the
`data` actions, this command, `grm write`, REML, fastGWA and `blup-snp`);
each maps it to its own loader slice.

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

The v2 builder adds `--part`, `--sparse-cutoff`, `--geno`, `--autosome-num`,
`--xchr-dc` and the BGEN decoding controls (`--dc`, `--dosage-call`,
`--hard-call-thresh`, `--info`); they are specified in [GRM v2](grm_v2.md).
BGEN/PGEN input and any `--part`/`--sparse-cutoff` modifier select that builder
automatically, and it rejects `--inbred`, `--f3-diagonal`,
`--subpopulation-file`, `--rm-high-ld` and `--output-format gz`.

`association_only_` stays false and every other workflow field keeps its
scientific default; the actual-genotypes behavior of the construction path is
unchanged.

Combination and conflict rules:

- Exactly one genotype source; `--out` required. `--bgen`/`--mbgen` require
  `--sample`.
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

Dosage sources write the same binary/gzip sets. BGEN/PGEN output, including
the partition suffix and the sparse `.grm.sp` set, is specified in
[GRM v2](grm_v2.md).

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
| `--make-grm` | `grm build` | command alias (in the retired parser the bare trigger also selected the v2 builder) |
| `--make-grm-v1` / `--make-grm-bin` | `grm build` | command alias (retired spellings; the reference binary is the byte oracle) |
| `--make-grm-gz` | `grm build --output-format gz` | composed |
| `--make-grm-alg <0\|1>` | `grm build --algorithm <0\|1>` | rename |
| `--make-grm-f3` | `grm build --f3-diagonal` | rename (the gz-then-f3 legacy order, binary writer) |
| `--make-grm-d-v1` / `--make-grm-d-bin` | `grm build --dominance` | composed |
| `--make-grm-d-gz` | `grm build --dominance --output-format gz` | composed |
| `--dominance` | `grm build --dominance` | rename (construction role only) |
| `--make-grm-xchr` | `grm build --xchr` (legacy workflow) or `grm build --xchr --part 1 1` (the reference v2 path) | composed |
| `--make-grm-xchr-bin` | `grm build --xchr` | composed |
| `--make-grm-xchr-gz` | `grm build --xchr --output-format gz` | composed |
| `--make-grm-inbred` / `--make-grm-inbred-bin` | `grm build --inbred` | composed |
| `--make-grm-inbred-gz` | `grm build --inbred --output-format gz` | composed |
| `--sub-popu <file>` | `grm build --subpopulation-file <file>` | rename |
| `--rm-high-ld <x>` | `grm build --rm-high-ld <x>` | rename, same range |

The bare `--make-grm` and `--make-grm-xchr` raw triggers (and the
`--make-grm-alg` modifier when combined with them) no longer exist at HEAD. In
the pinned reference they also selected the separate v2 BLAS implementation of
the `GRM` module; that behavior is surfaced under new names by the
[GRM v2 family](grm_v2.md), whose differentials run those raw spellings on the
reference binary as the old side. The GRM input and
manipulation roles are covered by [GRM input operations](grm_input.md);
`grm build` is construction from a genotype source only.

## Explicit changes to legacy quirks

The typed CLI does not reproduce legacy quirks bug-for-bug; each is recorded in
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
- **bare trigger behavior (retired)** — the reference's bare `--make-grm`
  also selected the v2 builder. The typed equivalent is the
  explicit full-sample v2 run `grm build --part 1 1` ([GRM v2](grm_v2.md));
  the ordinary `grm build` command keeps the legacy workflow.
- **dosage inputs** — the reference rejected dominance on dosage data after
  reading it. The typed command routes dosage construction through the same
  `GRMConstructionWorkflow`, so that validation is unchanged; BGEN/PGEN input
  takes the v2 builder, which has no dominance-on-dosage combination.
- **`--rm-high-ld` range** — legacy accepted the value with a (0, 1) check at
  parse time; the new CLI enforces the same range and additionally rejects
  NaN/Inf spellings.

## Differential test matrix

Every row maps a new-CLI capability to legacy behavior that existing oracle
tests already cover; the ledger references the same ctest names. All names
below exist in `ctest --show-only` today.

| New CLI capability | Legacy invocation under test | Oracle ctest |
|---|---|---|
| `build` binary (default, `-v1`/`-bin` spellings) | `--make-grm-v1` / `--make-grm-bin` | `grm.standard`, `cli.typed_grm.artifacts` |
| `--algorithm 1` | `--make-grm-alg 1` | `grm.weighted`, `cli.typed_grm.artifacts` |
| missing values, marker counts | same triggers on missing-data fixtures | `grm.missing` |
| thread invariance | same triggers at 1/4 threads | `grm.threads` |
| `--output-format gz` | `--make-grm-gz` | `cli.typed_grm.artifacts` |
| `--dominance` (+ `.d.grm` set) | `--make-grm-d-bin` / `-d-v1` / `--dominance` | `grm.dominance`, `cli.typed_grm.artifacts` |
| `--xchr` (+ `--update-sex`) | `--make-grm-xchr-bin` | `grm.xchr`, `cli.typed_grm.artifacts` |
| `--inbred` | `--make-grm-inbred-bin` | `cli.typed_grm.artifacts` |
| `--f3-diagonal` | `--make-grm-f3`, and both f3+gz orders | `cli.typed_grm.artifacts` |
| `--subpopulation-file` | `--sub-popu` | `grm.subpopulation`, `workflow.fst` |
| shared filters (`--extract`, `--maf`, `--mbfile`, `--autosome`) | same flags with `--make-grm-v1` | `grm.keep_remove`, `format.mbfile` |
| option validation (legacy values) | invalid `--make-grm-alg`/`--rm-high-ld` | `cli.typed_grm.errors` |
| implementation: parser contract | — | `cli.grm_cli` |
| implementation: byte-identical artifacts | non-v2 triggers | `cli.typed_grm.artifacts` |
| implementation: help/usage/runtime contract | — | `cli.typed_grm.errors` |

The old oracle tests stay unchanged; they keep pinning the legacy surface
of the typed command tree. The implementation ctests added by this
slice:

| Implementation ctest | Pins |
|---|---|
| `cli.grm_cli` | parser: defaults, typed mapping, shared options (both f3+gz spellings included), help (exit 0), usage errors (exit 2) |
| `cli.typed_grm.artifacts` | byte-identical `grm.bin`/`grm.N.bin`/`grm.id`/`grm.gz` artifacts vs the equivalent non-v2 legacy invocations, across algorithm 0/1, gz, dominance, xchr, inbred, f3 (both f3+gz legacy orders), shared filters, subpopulation, rm-high-ld, and 1/4-thread scenarios |
| `cli.typed_grm.errors` | help exits 0 without a log, usage errors exit 2 without a log, unknown/legacy options rejected, runtime failures exit 1 with a log |
