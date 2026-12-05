# LD — new CLI specification

> **Status: migration.** These commands are available only as `gcta64 next ld
> ...`. They use CLI11 typed commands and call `LDWorkflow` directly through
> the shared genotype loaders. Raw flags, legacy subcommands and v2 dispatch
> are unchanged. No legacy argv translation is involved.

## Command syntax

    gcta64 next ld blocks <snp-list> [options]
    gcta64 next ld prune <rsq> [options]
    gcta64 next ld score [options]
    gcta64 next ld score-multi <set-list> [options]
    gcta64 next ld score-region [size] [options]
    gcta64 next ld max-rsq [options]

`--out` is required. Help exits 0; help and usage errors return before a log
is opened or data are read, and usage errors exit 2. Runtime analysis errors
keep the workflow diagnostics and exit 1. Real-valued options reject NaN and
Inf, including values that CLI11 range validators cannot reject by themselves.

## Shared input and filtering

Every genotype-backed action accepts `--keep`, `--remove`, `--extract`,
`--exclude`, `--chr`, `--autosome`, `--autosome-num`, `--maf`, `--max-maf`,
`--update-ref-allele`, `--update-freq` and `--threads`. Their filtering order
is the existing `GenotypeData` loader order. `--maf` is finite in `[0, 0.5]`;
`--max-maf` is finite and greater than zero; `--autosome-num` is in `[1,100]`.

The source rules are action-specific:

- `blocks` requires exactly one of `--bfile` or `--mbfile`.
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

All window and region sizes are specified in kb in the typed command and are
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
| `--ld-wind`, `--ld-pruning-wind`, `--make-grm-wt-wind` | `--window-kb` |
| `--ld-sig` | `--alpha` |
| `--ld-i` | `--include-q` |
| `--ld-rsq-cutoff` | `--rsq-cutoff` |
| `--ld-score-adj` | `--adjust` |
| `--ld-file` | `--score-file` |
| `--dominance` | `--dominance` on score, multi-score, region and max-r² |
| `--ld-step` | omitted; K15 records that no dispatch reads it |

Legacy trigger spellings on a `next ld` command are unknown options and usage
errors. Action combinations that legacy trigger precedence made order-
dependent cannot be expressed: exactly one action is required.

## Artifacts and differential coverage

The new and current legacy implementations must write byte-identical primary
artifacts at the same thread count. Representative cases run at 1 and 4
threads; no numerical normalization or baseline rewrite is permitted.

| Action | Primary artifacts |
|---|---|
| `blocks` | `.rsq.ld`, `.r.ld`, `.snp.ld` |
| `prune` | `.prune.in` |
| `score` | `.score.ld`, or `.d.score.ld` with dominance |
| `score-multi` | `.multi_score.ld`, or `.d.multi_score.ld` |
| `score-region` | `.score.ld`, or `.d.score.ld` |
| `max-rsq` | `.max_rsq.ld`, or `.d.max_rsq.ld` |

Implementation tests are `cli.ld_cli`, `cli.next_ld.artifacts` and
`cli.next_ld.errors`. Existing oracle tests remain unchanged, including all
failure scenarios. The machine-readable companion is the `ld` family in
`tests/cli_capability_ledger.json`, checked by `cli.capability_ledger.audit`.
