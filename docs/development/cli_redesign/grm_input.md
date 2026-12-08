# GRM input operations — new CLI specification

> **Status: implemented.** The commands are shipped as the top-level
> `gcta64 grm ...` entry. Their CLI11 parsers fill typed option slices and
> call the existing workflows or modules directly; they never construct
> canonical legacy argv. The raw `--grm*`, `--make-bK*` and manipulation
> flags have been removed from the binary; the pinned legacy reference binary
> (build-time `GCTA_LEGACY_REFERENCE`) keeps them as the historical oracle of
> the typed differential tests. The machine-readable companion is the
> `grm_input` family in `tests/cli_capability_ledger.json`, audited by
> `tests/audit_cli_capability_ledger.py`
> (`ctest -R cli.capability_ledger.audit`).

## Run contract

Help exits 0. Usage errors exit 2 before opening a log or reading analysis
data. Runtime analysis failures retain the existing diagnostic and exit 1.
Every explicit real, including positional cutoffs, must be finite; NaN and
Inf are usage errors. `--out <prefix>` and `--threads <1..1000>` are accepted
by every action, with `--out` required. Unless stated otherwise,
`--input-format` is `binary` or `gz` and `--output-format` is `binary` or
`gz`, both defaulting to `binary`. The GRM input rule is exactly one of
`--grm <prefix>` or `--mgrm <list>` on every action that reads GRM files;
giving both or neither is a parse-time error.

## Shared options

The family declares these options; each action accepts the subset marked
below, and everything else is a parse-time usage error, not a warning.

| Option | Argument / range | Default |
|---|---|---|
| `--grm <prefix>` | GRM file prefix | unset |
| `--mgrm <list>` | file of GRM prefixes | unset |
| `--input-format <f>` | `binary` \| `gz` | `binary` |
| `--output-format <f>` | `binary` \| `gz` | `binary` |
| `--keep <file>` | sample ID file | unset |
| `--remove <file>` | sample ID file | unset |
| `--grm-cutoff <x>` | finite `[0, 2]` | unset |
| `--grm-adj <x>` | finite `[0, 1]` | unset |
| `--dc <0\|1>` | dosage compensation level | unset |
| `--update-sex <file>` | sex file | unset |
| `--threshold <x>` | finite `[0, 1]` | unset |
| `--cutoff-detail` | flag | off |
| `--out <prefix>` | output prefix | required |
| `--threads <n>` | integer `[1, 1000]` | `OMP_NUM_THREADS`, else 1 |

Acceptance by action (`✓` accepted, `—` rejected as unknown):

| Option | convert | write | merge | align | prune-big-k | pca | cutoff | singleton | unify | subtract |
|---|---|---|---|---|---|---|---|---|---|---|
| `--grm` | ✓ | ✓ | — | — | ✓ | ✓ | ✓ | ✓ | — | — |
| `--mgrm` | — | ✓ | ✓ | ✓ | — | ✓ | — | — | ✓ | ✓ |
| `--input-format` | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | — | — | — | — |
| `--output-format` | ✓ | ✓ | ✓ | — | ✓ | — | — | — | — | — |
| `--keep` / `--remove` | — | ✓ | — | — | ✓ | ✓ | ✓ | ✓ | ✓ | — |
| `--grm-cutoff` | — | ✓ | — | — | — | ✓ | ✓ | — | — | — |
| `--grm-adj` | — | ✓ | — | — | — | — | — | — | — | — |
| `--dc` | — | ✓ | — | — | — | — | — | — | — | — |
| `--update-sex` | — | ✓ | — | — | — | — | — | — | — | — |
| `--threshold` | — | — | — | — | ✓ | — | — | — | — | — |
| `--cutoff-detail` | — | — | — | — | — | — | ✓ | — | — | — |

`convert`, `merge` and `align` take one mandatory GRM input through their
declared spelling only (`--grm` for convert, `--mgrm` for merge and align);
the opposite spelling is rejected. `cutoff` and `singleton` stream binary
GRMs, so no `--input-format` exists there; `align` has no `--output-format`
because its artifacts are always binary.

## Commands

### `grm convert`

    gcta64 grm convert --grm <prefix> --out <prefix> [options]

Converts exactly one GRM through `grm_conversion::convert`. It accepts
`--input-format` and `--output-format`, but no sample filter or manipulation.
Binary output is `<out>.grm.bin`, `<out>.grm.N.bin` and `<out>.grm.id`; gzip
output is `<out>.grm.gz` and `<out>.grm.id`.

### `grm write`

    gcta64 grm write (--grm <prefix> | --mgrm <list>) --out <prefix> [options]

Maps directly onto `grm_workflow::Operation::Write`. It accepts
`--input-format`, `--output-format`, `--keep`, `--remove`, `--grm-cutoff`,
`--grm-adj`, `--dc` and `--update-sex`. The cutoff is in `[0, 2]`, adjustment
is in `[0, 1]`, and dosage compensation is `0` or `1`. Two conflicts are
rejected at parse time (exit 2, no log): a multi-GRM input together with
`--grm-cutoff`, because the legacy validation silently suppressed the
requested cutoff, and `--dc` without `--update-sex`, because dosage
compensation needs the individual sexes. The remaining shared actions'
spellings (`--threshold`, `--cutoff-detail`) are rejected as unknown.

The workflow order is unchanged: read or merge, keep, remove, relatedness
cutoff, sex update, sampling-error adjustment, dosage compensation, subset,
then write. In particular, adjustment and dosage compensation are not moved
across the final subset. Primary artifacts have the same binary/gzip sets as
`convert`.

### `grm merge`

    gcta64 grm merge --mgrm <list> --out <prefix> [options]

Calls `grm_merge::merge` directly and accepts only the input/output format and
runtime options. It writes the common-sample weighted GRM in the usual
binary/gzip artifact sets. It applies no sample filters; a filtered or
otherwise manipulated merge is `grm write --mgrm` instead.

### `grm align`

    gcta64 grm align --mgrm <list> --out <prefix> [options]

Calls `grm_alignment::align` with `--input-format`. For every input prefix
`<source>`, it writes `<source>.aligned.grm.bin`,
`<source>.aligned.grm.N.bin` and `<source>.aligned.grm.id`; output is always
binary. `--out` names the run log, not these artifacts, and `--output-format`
plus the sample filters are rejected. The alignment module returns an error
for a list with no common individual and for duplicate IDs inside one input.

### `grm prune-big-k`

    gcta64 grm prune-big-k --grm <prefix> --threshold <x> --out <prefix> [options]

Maps to `grm_workflow::Operation::PruneBigK`, with the required threshold in
`[0, 1]`, input/output formats and optional `--keep`/`--remove`. This is the
dense, single-threshold legacy `GRMWorkflow` capability characterized by the
`--save-ram` path: off-diagonal values below the threshold become zero and the
diagonal is retained. It takes exactly one GRM (`--mgrm` is rejected) and
writes the standard binary/gzip GRM artifacts.

This command deliberately does not claim the distinct v2 `GRM::prune_fam`
semantics of `--make-bK-sparse` or the two-value v2 `--make-bK` form; the
[GRM v2 family](grm_v2.md) now implements them as `prune-big-k --sparse` and
`--set-value` on the same command.

### `grm pca <pcs>`

The positional target form is `grm pca <pcs>`; the count remains optional.

    gcta64 grm pca [pcs] (--grm <prefix> | --mgrm <list>) --out <prefix> [options]

Calls `grm_workflow::Operation::Pca`. The optional positional `pcs` is a
positive integer and defaults to 20, capped at the sample count when writing.
It accepts `--input-format`, `--keep`, `--remove` and `--grm-cutoff` in
`[0, 2]`. A multi-GRM input rejects the cutoff at parse time instead of
silently suppressing it. `--grm-adj`, `--dc`, `--update-sex` and
`--output-format` are rejected because the legacy PCA mapping discarded them,
read no marker counts and wrote no GRM artifacts; the cutoff and the
keep/remove filters keep their workflow mapping.

Outputs are `<out>.eigenval` and `<out>.eigenvec`. Production does not
normalize eigenvector signs. New/old comparisons at each thread count are
byte-exact for both files. The additional cross-thread comparison normalizes
only whole eigenvector-column signs, using exact absolute numeric text;
eigenvalues remain byte-exact.

### `grm cutoff`

    gcta64 grm cutoff --grm <prefix> --grm-cutoff <x> --out <prefix> [options]

Uses the existing v2 `GRM::cut_rel` implementation through a typed operation
entry point. The input is binary, `--grm-cutoff` is required in `[0, 2]`, and
`--keep` and `--remove` are applied by the module. `--cutoff-detail`
additionally writes `<out>.family.txt` and `<out>.singleton.txt`. The primary
output is `<out>.grm.bin`, `<out>.grm.N.bin` when the input carries a count
file (skipped with a warning otherwise, pinned by `grm.cutoff_without_counts`)
and `<out>.grm.id`. Input and output prefixes must differ.

### `grm singleton <cutoff>`

The positional target form is `grm singleton <cutoff>`.

    gcta64 grm singleton --grm <prefix> <cutoff> --out <prefix> [options]

Uses the same typed `GRM::cut_rel` operation in no-GRM, detailed mode,
matching the v2 `--grm-singleton` spelling. The positional cutoff is required
in `[0, 2]`; `--keep` and `--remove` are accepted. It writes
`<out>.family.txt` and `<out>.singleton.txt` and does not write a GRM or
`<out>.grm.id`. The detail output is inherent, so `--cutoff-detail` is not an
option here, and input and output prefixes must differ.

### `grm unify`

    gcta64 grm unify --mgrm <list> --out <prefix> [options]

Calls the v2 `GRM::unify_grm` through its typed entry point. Inputs are
binary; optional `--keep` then `--remove` filter the common IDs. For each
input `<dir>/<name>`, output is `<out-dir>/<name>_<out-basename>.grm.id` and
`.grm.bin`. No count file is produced, matching the existing module.

### `grm subtract`

    gcta64 grm subtract --mgrm <list> --out <prefix> [options]

Calls the v2 `GRM::subtract_grm` through its typed entry point. The list must
contain exactly two binary GRMs with identical ordered IDs and count files.
It writes `<out>.grm.bin`, `<out>.grm.N.bin` and `<out>.grm.id`. This is not
the separate MLMA `--mlma-subtract-grm` capability, and it applies no sample
filters; align the sample sets beforehand with `grm unify` or subset earlier
inputs with `grm write`.

## Legacy ownership and aliases (historical ledger)

These are historical mappings of retired spellings, kept so the capability
ledger stays complete. The capability ledger exclusively owns the eighteen parser spellings
`--grm`, `--grm-bin`, `--grm-gz`, `--mgrm`, `--mgrm-bin`, `--mgrm-gz`,
`--grm-cutoff`, `--grm-cutoff-v1`, `--grm-adj`, `--dc`, `--make-bK`,
`--grm-align`, `--pca`, `--cutoff-detail`, `--grm-singleton`, `--unify-grm`,
`--subtract-grm` and `--save-ram`. The binary aliases merge into
`--grm`/`--mgrm`; the gz spellings compose with `--input-format gz`;
`--grm-cutoff-v1` is the workflow cutoff alias behind `write`/`pca`;
`--make-bK` is `grm prune-big-k --threshold` in its dense legacy `--save-ram`
role only. `--save-ram` itself maps onto the same dense pruning capability:
the legacy dense prune path carries it beside `--make-bK`, and the LD mapping
keeps its workflow default without exposing the flag, so the role belongs
here and not to LD. The `--make-grm*` construction triggers stay recorded
under `grm_build` in the historical ledger; their GRM-input role was
contextual (the trigger decided whether a legacy run with `--grm` converted,
manipulated or constructed) and is not a second ownership claim here.

The v2-parser spellings `--grm-singleton <x>`, `--cutoff-detail`,
`--unify-grm` and `--subtract-grm` are entered in the ledger beside the
historical parser inventory in `tests/cli_ledger.json` (as exact extras,
because the coverage audit requires every inventoried spelling to be claimed
somewhere): `--grm-singleton <x>`
maps to `grm singleton <x>`; `--cutoff-detail` maps to the same flag on
`grm cutoff`; `--unify-grm` and `--subtract-grm` map to their respective
commands with `--mgrm`. Their typed entry points reuse the existing v2 module
state without serializing legacy flags.

Unknown legacy-spelled options remain usage errors under the typed entry. No noop flag
is introduced: in particular, singleton detail is inherent, alignment never
pretends to honour `--out` as an artifact prefix, and PCA does not accept
options that its legacy mapping ignored.

## Deferred v2 construction capabilities (now implemented)

`--make-grm-part`, `--make-grm-d-part`, `--make-grm-xchr-part` and
`--sparse-cutoff` were unimplemented in the typed family when this slice shipped. They
belong to the v2 BLAS construction pipeline, whose partition selection,
dominance/X state and sparse output were configured through static module
state; they are not GRM input operations and could not be mapped to
`GRMConstructionWorkflow` without changing the scientific implementation.
`--make-grm-d` (the bare dense dominance trigger) stayed with the v2
construction flag family for the same reason, and the v2 sparse/custom-value
big-K form was deferred for its distinct semantics.

The [GRM v2 family](grm_v2.md) now implements these capabilities: it added
the typed `GRM::ConstructionOptions`/`BigKOptions` configuration entry
points, moved the partition geometry out of function-local static state, and
exposes `gcta64 grm build --part/--sparse-cutoff` plus
`prune-big-k --sparse/--set-value`. The runner resolves the `.part_N_M`
output suffix before logger creation, initializes threads/BLAS through
`prepare_next_runtime`, and calls the v2 engine without legacy flag maps or
the GenotypeData construction loader. Construction-time X-chromosome dosage
compensation is the distinct `--xchr-dc` option, separate from the
`grm write --dc` manipulation role. Invalid numeric cutoffs and invalid
partition combinations are pre-log usage errors instead of the legacy
runtime diagnostics and overwrite quirks.

These capabilities live on the same `grm build` and `grm prune-big-k`
commands described in [GRM v2](grm_v2.md); this slice adds no separate
command for them. Its acceptance gate remains the unchanged v2/reference
suite, including `grm.partitions`, `cli.v2_flags.partitions`, `grm.xchr`,
`grm.sparse`, `error.grm_partitions` and the v2 flag errors, supplemented by
the `grm_v2` differentials that run the retired raw flags on the reference
binary and compare them against the typed commands at 1/4 threads.

## Verification matrix

`cli.grm_input_cli` covers typed defaults/mappings, help, missing inputs,
conflicts (multi-GRM cutoff, dc without sex), invalid positional counts and
NaN/Inf/range errors, plus the v2 big-K modifier contracts (`--sparse`,
`--set-value`). `cli.typed_grm.operations` compares every command's
primary artifacts against the equivalent existing raw invocation byte for
byte, with representative 1/4-thread cases; only the separate cross-thread
PCA eigenvector comparison uses the documented sign normalization.
`cli.typed_grm.operation_errors` checks help=0, pre-log/pre-data usage=2 and
runtime=1 with logs and existing diagnostics. The v2-specific matrix of
`grm build` and the v2 big-K pruner lives in the `grm_v2` family
(`cli.typed_grm.v2_artifacts`, `cli.typed_grm.v2_errors`). Existing build and
failure scenarios remain intact.

Underlying behavior is also pinned by the existing
`cli.typed_grm.operations`, `grm-manipulate`, `grm-merge`,
`grm-align`, `make-bk` and `grm-pca` tests, plus `cli.typed_grm.operations`,
`cli.typed_grm.operations`, `cli.v2_flags.partitions`, `grm.cutoff_without_counts`
and `analysis.grm_matrix.*`. The ledger audit checks command metadata,
artifact declarations, oracle names and exclusive legacy flag ownership.
