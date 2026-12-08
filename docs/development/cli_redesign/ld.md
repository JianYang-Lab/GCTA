# LD — new CLI specification

> **Status: implemented.** These commands are the top-level `gcta64 ld ...`
> entry, and no other entry point remains: the raw `--ld-*` flags and the old
> subcommand spellings have been removed from the binary. They use CLI11 typed
> commands: the six `LDWorkflow` analyses call the workflow directly through
> the shared genotype loaders, and `matrix` calls the parameterized v2
> `LD::process_main(const LD::Options&)`. No legacy argv translation is
> involved. The pinned legacy reference binary (build-time
> `GCTA_LEGACY_REFERENCE`) keeps the retired spellings only as the historical
> oracle of the typed differential tests.

## Command syntax

    gcta64 ld blocks <snp-list> [options]
    gcta64 ld prune <rsq> [options]
    gcta64 ld score [options]
    gcta64 ld score-multi <set-list> [options]
    gcta64 ld score-region [size] [options]
    gcta64 ld max-rsq [options]
    gcta64 ld matrix [options]

`--out` is required. Help exits 0; help and usage errors return before a log
is opened or data are read, and usage errors exit 2. Runtime analysis errors
keep the workflow diagnostics and exit 1. Real-valued options reject NaN and
Inf, including values that CLI11 range validators cannot reject by themselves.

## Shared input and filtering

Every genotype-backed action accepts `--keep`, `--remove`, `--extract`,
`--exclude`, `--chr`, `--autosome`, `--autosome-num`, `--maf`, `--max-maf`,
`--update-ref-allele`, `--update-freq` and `--threads`. The six LDWorkflow
actions filter through the existing `GenotypeData` loader order; `matrix`
feeds the same flags through the v2 `Pheno`/`Marker`/`Geno` registration.
`--maf` is finite in `[0, 0.5]`; `--max-maf` is finite in `(0, 0.5]`;
`--maf` cannot exceed `--max-maf`; `--autosome-num` is in `[1,100]`. The typed command records whether `--maf`
and `--max-maf` were given (`maf_given_`, `max_maf_given_`), because v2 `Geno`
treats explicit `--maf 0` differently from omission and the default
`max_maf_ = 0` must stay omitted; six-action runners ignore the flags.

The source rules are action-specific:

- `blocks` and `matrix` require exactly one of `--bfile` or `--mbfile`.
  BGEN/PGEN sources are usage errors on `matrix`: the pinned reference's
  BGEN/PGEN LD-matrix products are wrong, so the typed action keeps its
  PLINK/dosage inputs (pinned by `cli.typed_ld.errors`).
- `prune`, `score`, `score-multi` and `max-rsq` require exactly one of
  `--bfile`, `--mbfile`, `--dosage-mach <dose> <info>`,
  `--dosage-mach-gz <dose> <info>` or `--dosage-beagle <dose> <info>`.
- `score-region` requires exactly one of `--bfile`, `--mbfile` or
  `--score-file <file>`. It does not accept dosage input.

Dosage inputs also accept `--imput-rsq` (finite, `[0,1]`) and
`--update-imput-rsq`; either option with PLINK input is a usage error.
Chromosome selection is inactive in the legacy dosage
loader, so the new CLI rejects `--chr` and `--autosome` with dosage instead of
silently ignoring them. Dosage plus `--dominance` is rejected at parse time;
the legacy global validation rejected the same combination at runtime.

## Actions and typed mapping

The six LDWorkflow actions below are unchanged by the matrix addition. All
window and region sizes are specified in kb in the typed command and are
multiplied by 1000 by the runner before entering `LDWorkflow::Options`.

| Action | Action-specific options | Defaults and validation | Workflow operation |
|---|---|---|---|
| `blocks <snp-list>` | `--window-kb`, `--alpha`, `--include-q` | window 10000, finite `[1,20000]`; alpha 0.05, finite `>0` | `Blocks` |
| `prune <rsq>` | `--window-kb` | positional r² finite `[0.0001,0.9999]`; window 10000 | `Prune` |
| `score` | `--window-kb`, `--rsq-cutoff`, `--adjust`, `--dominance` | window 10000; r² cutoff 0, finite `[0,1]`; flags off | `MeanRsq` |
| `score-multi <set-list>` | same as `score` | same as `score` | `MultiSet` |
| `score-region [size]` | `--window-kb`, `--rsq-cutoff`, `--adjust`, `--dominance`, `--score-file` | optional segment size 200 kb, integer `[10,2147483]`; other defaults as `score` | `Region` |
| `max-rsq` | `--window-kb`, `--rsq-cutoff`, `--adjust`, `--dominance` | same as `score` | `MaxRsq` |

The positional files map to the block target list, multi-set list and pruning
cutoff fields. `--alpha` maps to `alpha_`, `--include-q` to `include_q_`,
`--adjust` to `adjust_ld_score_`, and `--score-file` to `region_file_`.
`step_` and `save_ram_` retain their workflow defaults and are not exposed.

## LD matrix

`matrix` does not go through `LDWorkflow`. The runner builds `LD::Options`
directly and calls the overloaded v2 entry point after registering the shared
v2 input modules (`Pheno`, `Marker`, `Geno`), with no legacy argv detour:

| `LD::Options` | Typed source | Notes |
|---|---|---|
| `output_file_` | `--out` + `".zld"` | the full output filename, opened by the LD constructor |
| `window_kb_` | `matrix_window_kb_` | integer, default 1000, CLI11 range `[0, 2147483]`; 0 selects the whole chromosome window, as the legacy `--ld-wind 0` |
| `r2_` | `--r2` flag | stored by the LD module but never consumed |

`--window-kb` is an integer on matrix: noninteger, NaN, Inf and negative
values are usage errors. `--r` and `--r2` are flags in a CLI11 option group
with `require_option(0, 1)`, so giving both is a usage error; neither given
means r. Preserved legacy quirk: the v2 LD module never reads the r^2
selector back, so `--r2` output is byte-identical to `--r` output. Dosage
inputs and the six-action-only options (`--alpha`, `--rsq-cutoff`,
`--adjust`, `--dominance`, `--score-file`) are not registered and are usage
errors, as are the raw `--ld-matrix` and `--ld-wind` spellings.

With `--score-file`, the workflow reads per-SNP scores instead of genotypes.
Sample/marker filters, `--window-kb`, `--rsq-cutoff` and `--adjust` have no
work in that branch and are usage errors. `--dominance` remains available
because it selects the `.d.score.ld` output name, matching the legacy writer.

## Legacy spellings and dead flags

| Legacy | New CLI |
|---|---|
| `--ld <snp-list>` | `ld blocks <snp-list>` |
| `--ld-pruning <rsq>` | `ld prune <rsq>` |
| `--ld-score` | `ld score` |
| `--ld-score-multi <set-list>` | `ld score-multi <set-list>` |
| `--ld-score-region [size]` | `ld score-region [size]` |
| `--ld-max-rsq` | `ld max-rsq` |
| `--ld-matrix` | `ld matrix` |
| `--ld-wind` | `--window-kb` (workflow actions 1-20000, matrix integer 0-2147483) |
| `--ld-pruning-wind`, `--make-grm-wt-wind` | `--window-kb` |
| `--ld-sig` | `--alpha` |
| `--ld-i` | `--include-q` |
| `--ld-rsq-cutoff` | `--rsq-cutoff` |
| `--ld-score-adj` | `--adjust` |
| `--ld-file` | `--score-file` |
| `--dominance` | `--dominance` on score, multi-score, region and max-r² |
| `--ld-step` | omitted; the retired parser validated a value that no dispatch read (K15, resolved) |

Legacy trigger spellings on a `gcta64 ld` command are unknown options and usage
errors. Action combinations that legacy trigger precedence made order-
dependent cannot be expressed: exactly one action is required.

## Artifacts and differential coverage

The typed implementation must write primary artifacts byte-identical to the
pinned reference binary at the same thread count. Representative cases run at 1 and 4
threads; no numerical normalization or baseline rewrite is permitted. The
`matrix` cases compare the raw `--ld-matrix` path against `gcta64 ld matrix`,
cover the default and explicit `--r`/`--r2` selectors, window 0 and a nonzero
window, sample/marker filters and a single-entry `--mbfile` list, and assert
that the same typed configuration writes identical `.zld` bytes at 1 and 4
threads; the typed log must report `Generating LD matrix` and must not contain
the legacy `Accepted options:` banner.

| Action | Primary artifacts |
|---|---|
| `blocks` | `.rsq.ld`, `.r.ld`, `.snp.ld` |
| `prune` | `.prune.in` |
| `score` | `.score.ld`, or `.d.score.ld` with dominance |
| `score-multi` | `.multi_score.ld`, or `.d.multi_score.ld` |
| `score-region` | `.score.ld`, or `.d.score.ld` |
| `max-rsq` | `.max_rsq.ld`, or `.d.max_rsq.ld` |
| `matrix` | `.zld` |

Implementation tests are `cli.ld_cli`, `cli.typed_ld.artifacts` and
`cli.typed_ld.errors`. The existing six LDWorkflow actions keep their parser
options, mapping, artifacts and error matrix unchanged; the matrix addition
only extends the shared validation lists. Existing oracle tests remain
unchanged, including all failure scenarios. The machine-readable companion is
the `ld` family in `tests/cli_capability_ledger.json`, checked by
`cli.capability_ledger.audit`.
