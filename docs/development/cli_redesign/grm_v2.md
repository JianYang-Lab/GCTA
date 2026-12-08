# GRM v2 typed construction and big-K pruner — new CLI specification

> **Status: implemented.** The commands are shipped as the top-level `gcta64 grm ...`
> entry and are the only way to drive the v2 construction and big-K
> capabilities: the raw v2 trigger flags and the legacy dispatch have been
> removed from the binary. The typed entry parses the new
> option names with its own
> parser and drives the existing v2 `GRM` module directly (`process_make_grm`
> BLAS construction and `GRM::prune_fam`). It never constructs canonical
> legacy argv. The pinned legacy reference binary (build-time
> `GCTA_LEGACY_REFERENCE`) keeps the retired raw spellings and is used only
> as the historical oracle of the typed differential tests. The
> machine-readable companion is the `grm_v2`
> family in `tests/cli_capability_ledger.json`, audited by
> `tests/audit_cli_capability_ledger.py`
> (`ctest -R cli.capability_ledger.audit`).

This slice implements the v2 capabilities that the `grm_build` and
`grm_input` families deferred: partitioned and sparse BLAS construction and
the sparse/custom-value big-K pruner. The construction refactor they asked
for (typed module configuration instead of function-local statics) is the
`GRM::ConstructionOptions`/`BigKOptions` entry points this slice drives.

## Run contract

Help exits 0. Usage errors exit 2 before opening a log or reading analysis
data. Runtime analysis failures retain the existing diagnostics and exit 1
with a log. Every explicit real, including `--sparse-cutoff`, `--geno` and
`--set-value`, must be finite; NaN and Inf are usage errors. `--out <prefix>`
and `--threads <1..1000>` are accepted by both commands, with `--out`
required. `--verbose` rides with the shared runtime slice: after a successful
runner it prints the same "Peak memory: <mem> GB; Virtual memory: <vmem> GB."
report as the legacy main path, stays off by default, and help output and
usage errors never print it (pinned by the `bare_additive`/`bare_dominance`
differential rows).

## v2 mode selection

- `gcta64 grm build` defaults to the unchanged `GRMConstructionWorkflow` of
  the `grm_build` family for PLINK and dosage input. BGEN/PGEN input selects
  the v2 typed BLAS builder automatically; `--part <total> <index>` or
  `--sparse-cutoff [<cutoff>]` select it for any input.
- `gcta64 grm prune-big-k` defaults to the unchanged dense legacy
  `GRMWorkflow` capability of the `grm_input` family. It enters the v2
  `GRM::prune_fam` pruner only when `--sparse` or `--set-value <value>` is
  given.
- `--geno`, `--autosome-num`, `--xchr-dc`, `--dc`, `--info`, `--dosage-call`
  and `--hard-call-thresh` are v2-only modifiers: given without a v2
  dispatcher they are usage errors instead of being silently ignored by the
  workflow. Conversely, the legacy-only modifiers `--inbred`, `--f3-diagonal`,
  `--subpopulation-file` and `--rm-high-ld`, and `--output-format gz`, are
  usage errors in v2 mode.

## Partition output suffix (pre-log)

With `--part <total> <index>`, the parser appends
`.part_<total>_<index>` to the `--out` prefix before the logger opens; the
index is zero-padded to the decimal width of `<total>` (12/1 runs write
`<out>.part_12_01.log`, `.part_12_01.grm.bin`, ...). The legacy path applies
the same suffix inside `GRM::register_option` before its log opens, so both
sides name logs and artifacts identically. Invalid partition geometry (non
integers, values below 1, index above total) is rejected at parse time; the
legacy runtime diagnostics for those cases never fire under the typed entry.

## Command syntax

    gcta64 grm build <one genotype source> --out <prefix> [options]

    gcta64 grm prune-big-k --grm <prefix> --threshold <x> --out <prefix> [options]

## `grm build` v2 options

The shared genotype input (exactly one source: `--bfile`, `--mbfile`, a
MACH/BEAGLE dosage pair, `--bgen`/`--mbgen` with `--sample`, or a
PGEN prefix/list as listed in [GRM build](grm.md)), the shared filters
(`--keep`, `--remove`, `--extract`, `--exclude`, `--chr`, `--autosome`,
`--maf`, `--max-maf`, `--update-ref-allele`, `--update-freq`), `--update-sex`
and `--threads` are accepted and passed to the v2 loader state exactly like
the legacy v2 path. The dosage sources keep the workflow path; BGEN/PGEN and
the explicit v2 modifiers use this builder. Build-specific options:

| Option | Type / range | Default | Typed config (`GRM::ConstructionOptions`) |
|---|---|---|---|
| `--part <total> <index>` | two integers, each `>= 1`, `index <= total` | unset | `num_parts_` / `part_`; selects the v2 builder |
| `--sparse-cutoff [<x>]` | bare flag or one finite real | `0.05` (bare) | `sparse_ = true`, `sparse_cutoff_`; selects the v2 builder |
| `--algorithm <a>` | `0` \| `1` | `0` | `algorithm_` (`isMtd` weighting for 1), shared with the legacy workflow |
| `--dominance` | flag | off | `dominance_` (`isDominance`, writes the `.d.grm` set) |
| `--xchr` | flag | off | `xchr_` (X-chromosome construction, needs `--update-sex`) |
| `--geno <rate>` | finite `[0, 1]` | `1.0` | `geno_rate_` (v2-only) |
| `--autosome-num <n>` | integer `[1, 100]` | `22` | shared genotype input slice (v2-only on build) |
| `--xchr-dc <0\|1>` | `0` none, `1` full | unset (`-1`) | `dosage_compensation_` (v2-only; requires `--xchr`) |

`--sparse-cutoff` has no range restriction beyond finiteness: negative and
other scientific cutoffs stay valid, because the legacy `--sparse-cutoff`
compares raw GRM values against them. The bare flag keeps the legacy 0.05
default and itself selects the v2 builder (the legacy spelling rides on the
bare `--make-grm` trigger).

The shared `--chr` and `--autosome` selections collapse the legacy argv-order
dependence into one rule: an additive or dominance v2 run pins the autosome
span, keeping an explicit `--chr` that stays inside `1..--autosome-num`
(rejected outside), while an X-chromosome run keeps the explicit selections
(exclusive autosome span or one chromosome). The one ambiguous combination,
`--autosome` plus an `--chr` outside the autosomes, is a parse-time usage
error; the legacy parser resolved it differently depending on argv order.

PGEN X-chromosome construction carries a documented scientific drift
between HEAD and the pinned reference (known issue K22 in
docs/development/known_issues.md): the typed builder reproduces HEAD raw,
not the reference. The `pgen` X row of `cli.typed_grm.v2_artifacts` is
therefore pinned by the independent numerical oracle instead of a pinned
byte comparison; the BGEN X and all other BGEN/PGEN rows keep the normal
reference-vs-typed differentials.

Conflicts, all rejected at parse time (exit 2, no log):

- `--xchr` and `--dominance` are mutually exclusive (as in `grm build`).
- `--xchr-dc` requires `--xchr`.
- v2 mode (any `--part`/`--sparse-cutoff`) rejects `--inbred`,
  `--f3-diagonal`, `--subpopulation-file`, `--rm-high-ld` and
  `--output-format gz`.
- `--geno`, `--autosome-num`, `--xchr-dc`, `--dc`, `--info`, `--dosage-call`
  and `--hard-call-thresh` without v2 mode.

Artifacts, with `<out>` the suffixed output prefix:

| Variant | Artifacts |
|---|---|
| `--part` additive | `<out>.part_<t>_<i>.grm.bin`, `.part_<t>_<i>.grm.N.bin`, `.part_<t>_<i>.grm.id` |
| `--part` with `--dominance` | the same set with the `.grm` stem replaced by `.part_<t>_<i>.d.grm` |
| `--part` with `--xchr` | the additive set (the X selection changes the values, not the names) |
| `--sparse-cutoff` (with or without `--part`) | `<out>[.part_<t>_<i>].grm.sp` and `.grm.id`; no dense artifacts |

## `grm prune-big-k` v2 options

`--grm`, `--threshold` (required, finite `[0, 1]`), `--keep`, `--remove`,
`--threads` and `--out` are shared with the dense legacy command.
Pruner-specific options:

| Option | Type / range | Default | Typed config (`GRM::BigKOptions`) |
|---|---|---|---|
| `--sparse` | flag | off | `sparse_ = true`; selects the v2 pruner |
| `--set-value <v>` | one finite real | unset | `custom_value_` with `has_custom_value_`; selects the v2 pruner |
| `--input-format <f>` | `binary` \| `gz` | `binary` | `grm_.input_binary_`; v2 mode accepts binary only |
| `--output-format <f>` | `binary` \| `gz` | `binary` | `output_binary_`; dense default only, see conflicts |

The threshold doubles as the v2 pruning cutoff, exactly like the first value
of the legacy `--make-bK`/`--make-bK-sparse` spellings. `--sparse` and
`--set-value` compose: sparse pairs keep their position and carry the custom
value (the legacy two-value `--make-bK-sparse` form).

Conflicts, all rejected at parse time (exit 2, no log):

- `--sparse` with any explicit `--output-format` value (`binary` included):
  the sparse pruner writes `.grm.sp` and has no dense artifact set.
- v2 pruner mode (`--sparse` or `--set-value`) rejects `--input-format gz`
  (the module streams the binary `.grm.bin` directly) and `--set-value`
  without `--sparse` rejects `--output-format gz` (the custom-value dense
  set is binary only).
- v2 pruner mode rejects a `--grm` prefix equal to `--out`.

Artifacts:

| Variant | Artifacts |
|---|---|
| `--sparse` | `<out>.grm.sp` (`id1`, `id2`, value rows) and `<out>.grm.id` |
| `--set-value` without `--sparse` | `<out>.grm.bin`, `<out>.grm.N.bin`, `<out>.grm.id` |

The default dense single-threshold run keeps writing the standard binary or
gzip set; that capability is owned by the `grm_input` family and is not
re-specified here.

## Typed entry points and legacy ownership

The runner maps the typed options straight onto `GRM::ConstructionOptions`
or `GRM::BigKOptions` and calls `GRM::process_construction` /
`GRM::process_big_k`; it does not build canonical legacy argv and does not go
through a flag map. The construction loader sets the same module state the
retired raw-flag registration built, including the additive/dominance autosome
forcing and the X-chromosome selection.

Legacy flag ownership in the ledger:

- `grm_v2` exclusively claims the nine parser spellings `--make-grm-part`,
  `--make-grm-d-part`, `--make-grm-xchr-part`, `--make-bK-sparse`,
  `--sparse-cutoff`, `--make-grm-d`, `--noblas`, `--num-vec` and
  `--trace-exact`. `--make-grm-d` is the bare dense dominance trigger,
  expressed as `build --dominance --part 1 1`; `--noblas`, `--num-vec` and
  `--trace-exact` are evidenced no-ops (the v2 parser lists them, no v2 code
  consumes them, and `cli.v2_flags.allowlisted_noops` pins the identical
  output with and without each flag).
- The bare `--make-grm` and `--make-grm-xchr` construction triggers stay
  owned by `grm_build`; this family records their dense v2 roles in
  `shared_legacy_flags`: the bare additive trigger is the full-sample
  `--part 1 1` run, and the bare X trigger is `--xchr --part 1 1`.
- `--make-bK` stays owned by `grm_input` (dense threshold role); its
  two-value custom-value form is consumed here through `--set-value`.
- `--make-grm-alg` stays owned by `grm_build`; the v2 builder consumes the
  same typed algorithm slice (`--algorithm`).
- `--dc` stays owned by `grm_input` (the `grm write --dc` manipulation
  role); the construction X dosage compensation it also carries is exposed
  here as the distinct `--xchr-dc` spelling.
- `--geno` is a v2-parser-only inventory spelling and is documented here
  rather than entered in the legacy ledger, like the other v2-only
  spellings of `grm_input`.

## Differential test matrix

Every row compares the raw v2 flags against the typed command on the same
fixture; primary artifacts are compared byte for byte. The legacy
construction workflow is never used as a baseline for the v2 paths.

| Typed capability | Raw v2 invocation under test | Scenario |
|---|---|---|
| `--part 3 1` / `3 3` (first/last index) | `--make-grm-part` | `part_first`, `part_last` |
| zero-padded suffix (12/1 → `.part_12_01`) | `--make-grm-part 12 1` | `part_zero_padded` |
| bare `--make-grm` (dense full sample, `--part 1 1`) + `--verbose` report | bare `--make-grm` | `bare_additive` |
| bare `--make-grm-d` (dense dominance, `--part 1 1 --dominance`) | bare `--make-grm-d` | `bare_dominance` |
| `--part` + `--dominance` | `--make-grm-d-part` | `dominance_part` |
| `--part` + `--algorithm 1` | `--make-grm-part` + `--make-grm-alg` | `algorithm_part` |
| shared filters (`--extract`, `--maf`, `--remove`) | same flags with `--make-grm-part` | `shared_filters_part` |
| `--geno` | `--geno` with `--make-grm-part` | `geno_part` |
| `--autosome-num` + `--autosome` | same flags with `--make-grm-part` | `autosome_num_part` |
| `--part` + `--xchr` + `--xchr-dc 0` + `--update-sex` | `--make-grm-xchr-part` + `--dc 0` | `xchr_part` |
| bare `--make-grm-xchr` + `--update-sex` + `--dc 0` (`--part 1 1 --xchr`) | bare `--make-grm-xchr` + `--dc 0` | `bare_xchr` |
| bare `--sparse-cutoff` (default 0.05) | `--make-grm --sparse-cutoff` | `sparse_default` |
| explicit `--sparse-cutoff 0.2` | `--make-grm --sparse-cutoff 0.2` | `sparse_explicit` |
| `--part` + `--sparse-cutoff` | `--make-grm-part` + `--sparse-cutoff` | `part_sparse` |
| `--mbfile` + `--sparse-cutoff` | `--mbfile` + `--make-grm --sparse-cutoff` | `mbfile_sparse` |
| `--update-freq` + `--part` | `--update-freq` with `--make-grm-part` | `freq_update_part` |
| `--update-ref-allele` + `--part --dominance` | same flags with `--make-grm-d-part` | `ref_allele_dominance_part` |
| big-K `--sparse` | `--make-bK-sparse <t>` | `big_k_sparse` |
| big-K `--sparse --set-value` | `--make-bK-sparse <t> <v>` | `big_k_sparse_custom` |
| big-K `--set-value` (+ `--keep`/`--remove`) | `--make-bK <t> <v>` | `big_k_dense_custom` |

Representative scenarios run at 1 and 4 threads; the differential at a given
thread count is byte-exact on both sides. When the pinned legacy reference
binary is configured (`GCTA_LEGACY_REFERENCE` at configure time), every row
also runs the raw v2 invocation on that binary and its primary artifacts must
match the typed output byte for byte, so the typed entry point stays identical
to the historical v2 implementation rather than only to the sibling in-tree
path. The `--update-ref-allele` row is discriminated through the marker counts
(`.grm.N.bin`) because the listed-SNP restriction, not the allele flip, is
what the file feeds into the construction; the `--update-freq` row changes
the GRM values themselves. Errors are pinned separately:

| Contract | Scenario |
|---|---|
| help exits 0 without a log (`grm build`, `grm prune-big-k`) | `v2_help_*` |
| `--part` arity, ranges and index order; NaN/Inf spellings | `part_*`, `sparse_cutoff_*`, `geno_nan`, `set_value_nan` |
| v2-incompatible legacy modifiers; v2-only modifiers without v2 mode | `v2_*`, `*_without_v2`, `xchr_dc_*` |
| prune format conflicts (sparse/custom dense, gz in/out, same prefix) | `prune_*` |
| runtime failures exit 1 with a log and the legacy diagnostics | `runtime_missing_bed`, `runtime_missing_grm` |

The underlying v2 behavior is additionally pinned by the existing
`grm.partitions`, `grm.xchr`, `grm.sparse`, `grm.prune_value`,
`grm.keep_remove`, `error.grm_partitions`, `cli.v2_flags.partitions` and
`cli.typed_grm.operations` tests. The implementation ctests of this
slice: `cli.grm_cli` and `cli.grm_input_cli` (parser contracts, including
the typed v2 fields) plus `cli.typed_grm.v2_artifacts` and
`cli.typed_grm.v2_errors` (the matrix above).
