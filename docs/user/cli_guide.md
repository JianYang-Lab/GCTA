# CLI guide

This is the user-facing entry point for the `gcta64` command line. Analyses are
selected by a command (and usually a subcommand), not by a raw `--flag`
trigger. The pinned legacy reference binary is kept only for verification; the
[CLI family specifications](../adr/0003-typed-cli-family-specifications.md)
are the exhaustive per-command contract for options, defaults, artifacts and
errors.

## Invocation

```text
gcta64 <command> [subcommand] [positionals] [options]
gcta64 --help
gcta64 <command> --help
gcta64 <command> <subcommand> --help
gcta64 <command> [subcommand] <positionals> --config <file>
```

- Command words and option names are lower-kebab-case (`load-model`,
  `--window-kb`).
- Exactly one command and action run per invocation. An option that cannot
  take effect on the action is a usage error.
- `--help` exits 0 without a log. Parse and usage errors exit 2 before a log is
  created or data is read. Runtime failures exit 1 and write diagnostics to
  `<out>.log`; ACAT writes no log.
- `--out <prefix>` is required wherever results are written. ACAT's `--out`
  (alias `--out-file`) is the complete output filename. `grm align` writes
  `<source>.aligned.grm.*` beside every input and uses `--out` for the log
  only; `grm unify` writes per-input
  `<out-dir>/<input-basename>_<out-basename>.grm.id` and `.grm.bin` and no
  count file. The specifications list every artifact.
- `--threads <n>` accepts `[1, 1000]`, default `OMP_NUM_THREADS` or 1 (ACAT
  has no `--threads`). `--verbose` reports peak memory after a successful run.

## Configuration and completion

Options can be stored in a TOML file (or an INI-style `key = value` file) and
loaded with `--config <file>`:

```toml
# reml.toml -- keys without a section apply to the selected action
grm = "out/grm"
pheno = "data/pheno.txt"
out = "out/reml"
threads = 4
```

```sh
gcta64 reml univariate --config reml.toml
gcta64 reml --config reml.toml univariate   # option before the action
gcta64 reml univariate --config reml.toml --threads 8  # CLI wins
```

The option may appear before or after the action. Keys without a section apply
to the selected action, while `[section]` headers address a nested command.
Command-line options override file values. A missing or unreadable file and an
unknown key are usage errors (exit 2). Keys are option names without the
leading `--`; flags take `true`/`false`.

Bash and Zsh completion definitions live in `scripts/completions/`:

```sh
source scripts/completions/gcta64.bash
```

```zsh
autoload -Uz compinit && compinit
source scripts/completions/gcta64.zsh
```

## Command tree

`gcta64 <command> --help` and `gcta64 <command> <subcommand> --help` list the
options of one action.

| Family | Commands | What they do |
|---|---|---|
| `grm` | `build`, `convert`, `write`, `merge`, `align`, `prune-big-k`, `pca`, `cutoff`, `singleton`, `unify`, `subtract` | GRM construction; format conversion; filtering, cutoff and dosage compensation; merging, alignment, unification and subtraction; big-K pruning; PCA; relatedness pruning and singleton output |
| `reml` | `univariate`, `bivariate [trait1 trait2]` | REML variance-component estimation; univariate also fits a null model without a GRM |
| `he` | `univariate`, `bivariate [trait1 trait2]` | HE regression from GRM files |
| `mlma` | `model`, `loco` | MLM association, ordinary or leave-one-chromosome-out |
| `fastgwa` | `lr`, `mlm`, `exact`, `binary`, `load-model <model-prefix>` | fastGWA linear regression, GRAMMAR-Gamma MLM, exact MLM, GLMM/SPA binary analysis and association from a saved model |
| `cojo` | `select`, `joint`, `cond <snp-list>`, `sblup <lambda>` | COJO model selection, joint and conditional analysis, SBLUP |
| `fastbat` | `gene <ma> <gene-list>`, `set <ma> <set-list>`, `segment <ma> [size]` | fastBAT gene, set and segment tests |
| `mbat` | `gene <ma> <gene-list>`, `set <ma> <set-list>` | mBAT-combo gene and set tests |
| `acat` | *(no subcommand)* | ACAT aggregation of summary-statistic p-values |
| `ld` | `matrix`, `blocks <snp-list>`, `prune <rsq>`, `score`, `score-multi <set-list>`, `score-region [size]`, `max-rsq` | LD matrix, blocks, pruning, scores and maximum pairwise r² |
| `paa` | *(no subcommand)* | Proportion of ancestral alleles |
| `ibc` | *(no subcommand)* | Inbreeding coefficients (`--all` for every estimator) |
| `fst` | *(no subcommand)* | Fst from `--subpopulation-file` groups (`--sub-popu` is an alias) |
| `pc` | `load <pc-file>`, `project <project-file> <pc-count>` | SNP loadings from PCs and sample projection |
| `gwas-adj-pc` | *(no subcommand)* | PC adjustment of GWAS summary statistics |
| `gsmr` | *(no subcommand)* | GSMR over `<exposure-list> <outcome-list>` |
| `mtcojo` | *(no subcommand)* | Multi-trait COJO over `<trait-list>` |
| `erm` | *(no subcommand)* | Expression relationship matrix |
| `ecojo` | `select <summary-file>`, `blup <summary-file> <lambda>` | eCOJO selection and BLUP |
| `simu` | `qt`, `cc <cases> <controls>` | Quantitative and case-control simulation |
| `data` | `make-bed`, `freq`, `freq-v1`, `freq-x`, `recode`, `recode-transposed`, `sum-geno-x`, `raw-illumina <file-list> <summary>`, `test-covar <template>` | PLINK/BGEN/PGEN conversion, frequencies, recoding, X-chromosome summaries, raw Illumina conversion and the covariate diagnostic |
| `blup-snp` | *(no subcommand)* | SNP-effect prediction from an individual BLUP file |
| `hapmap-distance` | *(no subcommand)* | HapMap genetic-distance conversion from a `.bim` |

## Common options

Each command accepts only the options its help lists. The shared slices are:

- **Genotype input.** Exactly one source, from those a command accepts:
  `--bfile`, `--mbfile`, `--dosage-mach`, `--dosage-mach-gz`,
  `--dosage-beagle`, `--bgen`/`--mbgen` with `--sample`, or `--pfile`,
  `--bpfile`, `--mpfile`, `--mbpfile`.
- **Filters.** `--keep`, `--remove`, `--extract`, `--exclude`, `--chr <n>`
  (`[1, 100]`; an inclusive range on some `data` actions), `--autosome`,
  `--autosome-num` (`[1, 100]`, default 22), `--maf` (`[0, 0.5]`), `--max-maf`
  (`(0, 0.5]`, and not below `--maf`), `--update-ref-allele`, `--update-freq`.
- **Region and single-SNP filters.** `--extract-snp`, `--exclude-snp`,
  `--extract-region-snp`, `--exclude-region-snp`, `--extract-region-bp` and
  `--exclude-region-bp`, on the PLINK-backed commands that read through the
  shared loader. Windows are integers in `[1, 100000]` kb, and all windows on
  one command must match. Dosage input keeps only the single-SNP pair; BGEN
  `data make-bed` rejects all six.
- **Chromosomes.** PLINK input read through the legacy loader requires numeric
  `.bim` chromosome codes; a non-numeric label such as `X` fails at runtime
  with exit 1. This includes `grm build` without v2, `mlma`, `cojo`,
  `fastbat`/`mbat`, the six `ld` workflow actions except `ld matrix`, the
  population/PC commands, `simu`, `blup-snp` and legacy `data` paths.
  `ld matrix`, `fastgwa`, the other `data` actions and `gsmr`/`mtcojo` use the v2
  loader, which maps `X`/`Y`/`XY`/`MT`. The specifications list each family's
  loader.
- **GRM input.** `reml univariate` takes no GRM (null model) or exactly one of
  `--grm`/`--mgrm`; `reml bivariate` and both `he` actions require exactly one.
  MLMA accepts at most one; the `grm` actions document which spelling each one
  takes.
- **Phenotypes and covariates.** `--pheno <file>`, the 1-based `--mpheno <n>`
  column, and `--qcovar`/`--covar` where the analysis supports them.
- **Accelerator.** `--device <cpu|cuda|metal>` (default `cpu`; `metal` on
  `grm build`, `ld matrix`, `ld score` and `ld prune`, `cuda` also on `grm pca`
  and `reml`) and `--gpu-id <n>` (default `0`, requires `--device cuda` or
  `--device metal`) enable GPU acceleration. An unknown device or `--gpu-id`
  with CPU is a usage error (exit 2, no log). A build without that backend, an
  unusable device or an out-of-range id fails at runtime (exit 1, log only)
  instead of falling back to the CPU. The one exception is `reml` on CUDA: a
  non-positive-definite V is inverted with LU on the CPU, with a warning in the
  log.

## Retired flags

The table covers common retired flags only; it is not exhaustive. The
[CLI family specifications](../adr/0003-typed-cli-family-specifications.md) and
the [capability ledger](../../tests/cli_capability_ledger.json) hold the
complete mapping. Unless a row says otherwise, the reference accepts the
retired spelling and the current binary accepts the replacement.

| Retired flag(s) | Current command or option |
|---|---|
| `--make-grm`, `--make-grm-v1`, `--make-grm-bin`, `--make-grm-gz`, `--make-grm-d-*`, `--make-grm-xchr-*`, `--make-grm-inbred-*`, `--make-grm-part` | `grm build`, with `--output-format gz`, `--dominance`, `--xchr`, `--inbred` or `--part` |
| `--sparse-cutoff [<x>]` | `grm build --sparse-cutoff [<x>]` |
| `--make-bK*`, `--save-ram` | `grm prune-big-k --threshold <t> [--sparse] [--set-value <v>]` |
| `--grm`, `--mgrm`, `--grm-cutoff`, `--grm-adj`, `--dc`, `--update-sex` | Same names on the owning GRM or REML command |
| `--pca [pcs]` | `grm pca [pcs]` |
| `--reml`, `--reml-bivar [t1 t2]` | `reml univariate`, `reml bivariate [t1 t2]` |
| `--reml-*` solver and modifier flags | Mapped per family; for example `--reml-alg` → `--algorithm` and `--reml-bivar-prevalence` → `--prevalence` |
| `--reml-bivar-nocove`, `--reml-bivar-lrt-rg`, `--reml-bivar-no-constrain` | `reml bivariate --ignore-residual-covariance`, `--fixed-correlation`, `--no-correlation-constrain` |
| `--HEreg`, `--HEreg-bivar [t1 t2]` | `he univariate`, `he bivariate [t1 t2]` |
| `--mlma`, `--mlma-loco`, `--mlma-subtract-grm`, `--mlma-no-adj-covar` | `mlma model`/`loco`, `--subtract-grm`, `--no-adjust-covariates` |
| `--fastGWA-lr`, `--fastGWA-mlm`, `--fastGWA-mlm-exact`, `--fastGWA-mlm-binary`, `--load-model` | `fastgwa lr`, `mlm`, `exact`, `binary`, `load-model <prefix>` |
| `--cojo-slct`, `--cojo-joint`, `--cojo-cond`, `--cojo-sblup`, `--cojo-file`, `--cojo-p`, `--cojo-wind`, `--cojo-collinear`, `--cojo-gc` | `cojo select`/`joint`/`cond`/`sblup` with `--summary-file`, `--p-cutoff`, `--window-kb`, `--collinearity`, `--genomic-control` |
| `--fastBAT*`, `--mBAT-combo*` | The `fastbat`/`mbat` actions and their options |
| `--acat` | `acat --gene-list <file> --snp-list <file> --out <file>` |
| `--ld`, `--ld-pruning`, `--ld-score*`, `--ld-max-rsq`, `--ld-matrix` | `ld blocks`, `prune`, `score`, `score-multi`, `score-region`, `max-rsq`, `matrix` |
| `--ld-wind`, `--ld-pruning-wind` | `--window-kb` |
| `--paa`, `--ibc`, `--ibc-all`, `--fst` | `paa <file>`, `ibc`, `ibc --all`, `fst --subpopulation-file <file>` |
| `--pc-loading`, `--project-loading`, `--gwas-adj-pc*` | `pc load`, `pc project`, `gwas-adj-pc` |
| `--gsmr-file`, `--mtcojo-file`, `--gsmr-direction`, `--gsmr-so`, `--gsmr-snp-min`, `--mtcojo-bxy` | `gsmr`/`mtcojo` with `--direction`, `--sample-overlap`, `--snp-min`, `--bxy-file` |
| `--make-erm*`, `--ecojo-*` | `erm`, `ecojo select`/`blup` with `--p-cutoff`, `--collinearity` |
| `--simu-qt`, `--simu-cc`, `--simu-*` | `simu qt`/`cc` with `--rep`, `--hsq`, `--prevalence`, `--causal`, `--seed`, `--effect-model`, `--em-bayes-b`, `--output-causal` |
| `--make-bed`, `--freq*`, `--recode*`, `--recodet`, `--sum-geno-x`, `--raw-*`, `--test-covar` | The matching `data` actions |
| `--blup-snp`, `--hapmap-genet-dst` | `blup-snp <indi-blup-file>`, `hapmap-distance <map-prefix> --bfile <prefix>` |
| `--thread-num`, `--out` | `--threads`, `--out` |
| `--diff-freq <x>` | Same name on `cojo`, `fastbat`, `mbat`, `gsmr` and `mtcojo` (default 0.2); the reference accepts it for `gsmr`/`mtcojo`, but rejects it for `cojo`/`fastbat`/`mbat` and keeps 0.2 |

`--fastGWA`, `--fastGWA-gram`, `--reml-bendV`, `--cojo-actual-geno`, `--ld-step`, `--bfile2`, `--ssq` and `--dosage` have no replacement; `--reml-detail` is only on `fastgwa`.

## Examples

```sh
# GRM from PLINK genotypes, then univariate REML
gcta64 grm build --bfile data/geno --out out/grm --threads 4
gcta64 reml univariate --grm out/grm --pheno data/pheno.txt --out out/reml --threads 4

# fastGWA MLM with a precomputed sparse GRM
gcta64 fastgwa mlm --bfile data/geno --grm-sparse out/sparse \
    --pheno data/pheno.txt --mpheno 1 --out out/fastgwa --threads 4

# COJO model selection
gcta64 cojo select --bfile data/geno --summary-file data/summary.ma --out out/cojo

# BGEN to PLINK
gcta64 data make-bed --bgen data/chr1.bgen --sample data/chr1.sample --out out/chr1

# ACAT over gene and SNP lists; --out/--out-file is the exact output file
gcta64 acat --gene-list data/genes.txt --snp-list data/snps.txt --out out/acat.csv
```
