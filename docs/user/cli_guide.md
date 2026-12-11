# CLI guide

This is the user-facing entry point for the `gcta64` command line. Every
analysis is selected by a command (and usually a subcommand) instead of a raw
`--flag` trigger. The raw flag interface has been removed from the binary; the
pinned legacy reference binary is kept only for differential verification of
the current commands.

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
- `--config <file>` loads options from a TOML or INI-style file on every
  command family. The option may appear before or after the action; keys
  without a section apply to the selected action, while explicit
  `[section]` headers address a nested command. Command-line options always
  override config values; a missing or unreadable file and an unknown key are
  usage errors (exit 2).
- Help exits 0 without creating a log.
- Parse and usage errors exit 2 before a log is created or data is read.
- Runtime analysis failures exit 1 and keep the existing diagnostics in
  `<out>.log`.
- Every command that writes results requires `--out <prefix>`. The standalone
  ACAT command is the exception: its `--out` (alias `--out-file`) is the
  complete output filename.
- `--threads <n>` accepts `[1, 1000]`. When omitted, `OMP_NUM_THREADS` is
  used, otherwise 1. It bounds the OpenMP threads; on macOS the Accelerate
  BLAS reads neither and follows `VECLIB_MAXIMUM_THREADS` instead. ACAT has
  no `--threads` option. `--verbose` prints the peak and virtual memory
  report after a successful run.

## Configuration files and shell completion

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
gcta64 reml --config reml.toml univariate   # same file, option before the action
gcta64 reml univariate --config reml.toml --threads 8  # CLI overrides the file
```

A file may also group keys under the action that owns them, for example
`[univariate]` or `[build]`. Configuration keys are option names without the
leading `--`; flags take `true`/`false`.

Shell completion definitions for Bash and Zsh live in
`scripts/completions/gcta64.bash` and `scripts/completions/gcta64.zsh`:

```sh
source scripts/completions/gcta64.bash
```

```zsh
autoload -Uz compinit && compinit
source scripts/completions/gcta64.zsh
```

## Command tree

All commands below are registered by `src/cli/NextCli.cpp` and the family
parsers in `src/cli/*Cli.cpp`.

| Family | Commands | What they do |
|---|---|---|
| `grm` | `build`, `convert`, `write`, `merge`, `align`, `prune-big-k`, `pca`, `cutoff`, `singleton`, `unify`, `subtract` | GRM construction from genotypes; format conversion; filtering, cutoff, adjustment and dosage compensation; merging, alignment, unification and subtraction; dense or sparse big-K pruning; PCA of a GRM; relatedness pruning and singleton output |
| `reml` | `univariate`, `bivariate [trait1 trait2]` | REML variance-component estimation from GRM files |
| `he` | `univariate`, `bivariate [trait1 trait2]` | HE regression from GRM files |
| `mlma` | `model`, `loco` | MLM association analysis, ordinary or leave-one-chromosome-out |
| `fastgwa` | `lr`, `mlm`, `exact`, `binary`, `load-model <model-prefix>` | fastGWA linear regression, GRAMMAR-Gamma MLM, exact MLM, GLMM/SPA binary trait analysis, and association from a saved model |
| `cojo` | `select`, `joint`, `cond <snp-list>`, `sblup <lambda>` | COJO model selection, joint analysis, conditional analysis and SBLUP |
| `fastbat` | `gene <ma> <gene-list>`, `set <ma> <set-list>`, `segment <ma> [size]` | fastBAT gene-based, set-based and segment-based tests |
| `mbat` | `gene <ma> <gene-list>`, `set <ma> <set-list>` | mBAT-combo gene-based and set-based tests |
| `acat` | *(no subcommand)* | ACAT aggregation of summary-statistic p-values |
| `ld` | `matrix`, `blocks <snp-list>`, `prune <rsq>`, `score`, `score-multi <set-list>`, `score-region [size]`, `max-rsq` | LD matrix, LD blocks, pruning, LD scores and maximum pairwise r² |
| `paa` | *(no subcommand)* | Proportion of ancestral alleles from an ancestral-allele file |
| `ibc` | *(no subcommand)* | Inbreeding coefficients (`--all` for every estimator) |
| `fst` | *(no subcommand)* | Fst from `--subpopulation-file` groups (`--sub-popu` remains an alias) |
| `pc` | `load <pc-file>`, `project <project-file> <pc-count>` | SNP loadings from PCs and sample projection |
| `gwas-adj-pc` | *(no subcommand)* | PC adjustment of GWAS summary statistics |
| `gsmr` | *(no subcommand)* | GSMR over `<exposure-list> <outcome-list>` |
| `mtcojo` | *(no subcommand)* | Multi-trait COJO over `<trait-list>` |
| `erm` | *(no subcommand)* | Expression relationship matrix |
| `ecojo` | `select <summary-file>`, `blup <summary-file> <lambda>` | eCOJO selection and BLUP |
| `simu` | `qt`, `cc <cases> <controls>` | Quantitative and case-control trait simulation |
| `data` | `make-bed`, `freq`, `freq-v1`, `freq-x`, `recode`, `recode-transposed`, `sum-geno-x`, `raw-illumina <file-list> <summary>`, `test-covar <template>` | PLINK/BGEN/PGEN conversion, allele frequencies, recoding, X-chromosome summaries, raw Illumina conversion and the covariate diagnostic |
| `blup-snp` | *(no subcommand)* | SNP-effect prediction from an individual BLUP file |
| `hapmap-distance` | *(no subcommand)* | HapMap genetic-distance conversion from a `.bim` |

## Shared option slices

The family parsers reuse the slices in `src/cli/NextOptions.cpp` and
`src/cli/RemlOptions.cpp`:

- **Genotype input.** Exactly one source, from the subset a command accepts:
  `--bfile <prefix>`, `--mbfile <list>`, `--dosage-mach <dose> <info>`,
  `--dosage-mach-gz <dose> <info>`, `--dosage-beagle <dose> <info>`,
  `--bgen <file>`/`--mbgen <list>` with `--sample <file>`, or
  `--pfile <prefix>`, `--bpfile <prefix>`, `--mpfile <list>`,
  `--mbpfile <list>`.
- **Genotype filters.** `--keep`, `--remove`, `--extract`, `--exclude`,
  `--chr <n>` (or an inclusive range on `data make-bed`, `freq`, `freq-x`
  and `recode-transposed`), `--autosome`, `--autosome-num`, `--maf`,
  `--max-maf`,
  `--update-ref-allele`, `--update-freq`.
- **Region and single-SNP filters.** `--extract-snp <snp>`,
  `--exclude-snp <snp>`, `--extract-region-snp <snp> <kb>`,
  `--exclude-region-snp <snp> <kb>`, `--extract-region-bp <chr> <bp> <kb>`
  and `--exclude-region-bp <chr> <bp> <kb>` on every PLINK-backed command
  that reads through the shared loader (except `ld matrix` and the GRM v2
  partition/sparse/BGEN/PGEN mode). Region windows are integers in
  `[1, 100000]` kb, all given windows must share one kb value, and the four
  region spellings are usage errors with a dosage source while the
  single-SNP pair stays available; all six are usage errors on
  `data make-bed` with a BGEN source. Commands that read through the shared
  PLINK loader (`grm build` without v2, `mlma`, `ld`, `cojo`, `fastbat`,
  `mbat`, `paa`, `ibc`, `fst`, `simu`, `blup-snp`, `data freq-v1` and
  `data recode`) require numeric chromosome codes in `.bim`; a non-numeric
  label such as `X` fails at runtime with exit 1, so recode `X`/`Y`/`MT` to
  numbers (for example `23`/`24`/`25`) first.
- **GRM input.** `--grm <prefix>` xor `--mgrm <list>` for REML and HE; MLMA
  accepts at most one; the `grm` actions document which spelling each one
  takes.
- **Phenotype input.** `--pheno <file>` and the 1-based `--mpheno <n>` column
  for the phenotype-based analyses.
- **Runtime.** `--out <prefix>` (required) and `--threads <n>`.
- **Accelerator.** `--device <cpu|cuda>` (default `cpu`) and `--gpu-id <n>`
  (default `0`, requires `--device cuda`) select run-time CUDA execution on the
  commands that support it: `grm build`, `grm pca`, `ld matrix`, `ld score`,
  `ld prune`, `reml univariate` and `reml bivariate`. CUDA requires a build
  configured with `-DGCTA_ENABLE_CUDA=ON`; a CPU-only build, an unknown device
  or an invalid GPU id fails loudly instead of falling back to the CPU, and it
  fails before the command creates an output file, so only the log is left.
  `reml` is the one logged exception: a V that is not positive definite is
  inverted with LU on the CPU, with a warning in the log for each such
  inversion.

## Legacy flags to commands

The table maps the commonly used retired flags. The pinned legacy reference
binary accepts the left column; the current binary accepts the right column.

| Legacy flag | Command / option |
|---|---|
| `--make-grm` | `grm build` (legacy workflow) or `grm build --part 1 1` (the reference's v2 full-sample path) |
| `--make-grm-v1`, `--make-grm-bin` | `grm build` |
| `--make-grm-gz` | `grm build --output-format gz` |
| `--make-grm-alg <0\|1>` | `grm build --algorithm <0\|1>` |
| `--make-grm-d-v1`, `--make-grm-d-bin` | `grm build --dominance` |
| `--make-grm-xchr-bin` | `grm build --xchr` |
| `--make-grm-inbred-bin` | `grm build --inbred` |
| `--make-grm-part <total> <index>` | `grm build --part <total> <index>` |
| `--sparse-cutoff [<x>]` | `grm build --sparse-cutoff [<x>]` |
| `--make-bK <t> [<v>]` | `grm prune-big-k --threshold <t>` (add `--set-value <v>` for the custom value) |
| `--make-bK-sparse <t> [<v>]` | `grm prune-big-k --threshold <t> --sparse` (add `--set-value <v>` for the custom value) |
| `--grm`, `--mgrm` | `--grm`, `--mgrm` on the GRM read/manipulation commands, REML, HE and MLMA |
| `--grm-cutoff`, `--grm-adj`, `--dc`, `--update-sex`, `--keep`, `--remove` | Same names on the command that owns the role |
| `--extract-snp`, `--exclude-snp`, `--extract-region-snp`, `--exclude-region-snp`, `--extract-region-bp`, `--exclude-region-bp` | Same names on `data make-bed`/`freq-v1`/`recode`, `grm build`, `mlma model`/`loco`, the six `ld` LD-workflow actions, `paa`/`ibc`/`fst`/`pc load`/`pc project`/`gwas-adj-pc`, `blup-snp`, `simu qt`/`cc`, the `cojo` actions and the `fastbat`/`mbat` actions/`cc` |
| `--save-ram` | `grm prune-big-k --threshold` (dense big-K pruning role) |
| `--reml` | `reml univariate` |
| `--reml-bivar [t1 t2]` | `reml bivariate [t1 t2]` |
| `--reml-alg`, `--reml-maxit`, `--reml-priors`, `--reml-priors-var`, `--reml-fixed-var`, `--reml-no-constrain`, `--reml-inv-mtd`, `--reml-diagV-adj`, `--reml-diag-mul`, `--reml-no-lrt`, `--reml-lrt`, `--reml-force-converge`, `--reml-allow-no-converge`, `--reml-amzvc`, `--reml-bending`, `--reml-diag-one`, `--reml-pred-rand`, `--reml-est-fix`, `--reml-est-fix-varcov`, `--reml-wfam` | Drop the `reml` prefix: `--algorithm`, `--maxit`, `--priors`, `--priors-var`, `--fixed-var`, `--no-constrain`, `--inversion`, `--diag-adj`, `--diag-mul`, `--no-lrt`, `--lrt`, `--force-converge`, `--allow-no-converge`, `--amzvc`, `--bending`, `--diag-one`, `--pred-rand`, `--est-fix`, `--est-fix-varcov`, `--within-family` |
| `--reml-bivar-prevalence` | `reml bivariate --prevalence` (one value for both traits or two values) |
| `--reml-bivar-nocove` | `reml bivariate --ignore-residual-covariance` |
| `--reml-bivar-lrt-rg` | `reml bivariate --fixed-correlation` |
| `--reml-bivar-no-constrain` | `reml bivariate --no-correlation-constrain` |
| `--reml-detail` | Not offered on `reml`; `fastgwa` has `--reml-detail` |
| `--reml-bendV` | Not carried (legacy no-op) |
| `--HEreg` | `he univariate` |
| `--HEreg-bivar [t1 t2]` | `he bivariate [t1 t2]` |
| `--mlma` | `mlma model` |
| `--mlma-loco` | `mlma loco` |
| `--mlma-subtract-grm <prefix>` | `mlma model --subtract-grm <prefix>` |
| `--mlma-no-adj-covar`, `--mlma-no-preadj-covar` | `mlma --no-adjust-covariates` |
| `--fastGWA-lr` | `fastgwa lr` |
| `--fastGWA-mlm` | `fastgwa mlm` |
| `--fastGWA-mlm-exact` | `fastgwa exact` |
| `--fastGWA-mlm-binary` | `fastgwa binary` |
| `--load-model <prefix>` | `fastgwa load-model <prefix>` |
| `--save-fastGWA-mlm-residual` | `fastgwa mlm --save-residual` |
| `--cojo-slct` | `cojo select` |
| `--cojo-joint` | `cojo joint` |
| `--cojo-cond <file>` | `cojo cond <file>` |
| `--cojo-sblup <lambda>` | `cojo sblup <lambda>` |
| `--cojo-file <file>` | `--summary-file <file>` |
| `--cojo-top-SNPs <n>` | `--top-snps <n>` |
| `--cojo-p <p>`, `--cojo-wind <kb>`, `--cojo-collinear <c>` | `--p-cutoff`, `--window-kb`, `--collinearity` |
| `--cojo-gc [auto\|<v>]` | `--genomic-control auto\|<v>` |
| `--diff-freq <x>` | Same name on `cojo`, `fastbat`, `mbat`, `gsmr` and `mtcojo` (default 0.2). `cojo`, `fastbat` and `mbat` keep a SNP only when its summary frequency differs from the reference by less than `x`, so `1` still drops a 0-versus-1 difference; `gsmr` and `mtcojo` drop a SNP only when the difference exceeds `x`, so `1` disables the check there |
| `--restrict-output-pC <p>` | `--conditional-output-p <p>` |
| `--cojo-actual-geno` | Not carried (legacy no-op) |
| `--fastBAT` + `--fastBAT-gene-list` / `--fastBAT-set-list` / `--fastBAT-seg` | `fastbat gene <ma> <gene-list>` / `fastbat set <ma> <set-list>` / `fastbat segment <ma> [size]` |
| `--fastBAT-wind`, `--fastBAT-ld-cutoff`, `--fastBAT-write-snpset` | `--window-kb`, `--ld-cutoff`, `--write-snpset` |
| `--mBAT-combo` + `--mBAT-gene-list` / `--mBAT-set-list` | `mbat gene <ma> <gene-list>` / `mbat set <ma> <set-list>` |
| `--mBAT-wind`, `--mBAT-ld-cutoff`, `--mBAT-svd-gamma`, `--mBAT-print-all-p`, `--mBAT-write-snpset` | `--window-kb`, `--ld-cutoff`, `--svd-gamma`, `--print-all-p`, `--write-snpset` |
| `--acat` | `acat --gene-list <file> --snp-list <file> --out <file>` (or `--out-file`) |
| `--gsmr-file <exposure> <outcome>` | `gsmr <exposure-list> <outcome-list>` |
| `--mtcojo-file <traits>` | `mtcojo <trait-list>` |
| `--gsmr-direction`, `--gsmr-so`, `--gsmr-snp-min`, `--mtcojo-bxy` | `--direction`, `--sample-overlap`, `--snp-min`, `--bxy-file` |
| `--pca [pcs]` | `grm pca [pcs]` |
| `--pc-loading <prefix>` | `pc load <pc-file>` |
| `--project-loading <prefix> <n>` | `pc project <project-file> <pc-count>` |
| `--gwas-adj-pc <list>` | `gwas-adj-pc <pc-file> <list-file>` |
| `--gwas-adj-pc-wind <kb>` | `gwas-adj-pc --window-kb <kb>` |
| `--paa <file>`, `--ibc`, `--ibc-all`, `--fst` | `paa <file>`, `ibc`, `ibc --all`, `fst --subpopulation-file <file>` |
| `--ld <snp-list>` | `ld blocks <snp-list>` |
| `--ld-pruning <rsq>` | `ld prune <rsq>` |
| `--ld-score`, `--ld-score-multi <list>`, `--ld-score-region [size]`, `--ld-max-rsq` | `ld score`, `ld score-multi <set-list>`, `ld score-region [size]`, `ld max-rsq` |
| `--ld-matrix` | `ld matrix` |
| `--ld-wind <kb>`, `--ld-pruning-wind <kb>` | `--window-kb <kb>` |
| `--ld-sig`, `--ld-i`, `--ld-rsq-cutoff`, `--ld-score-adj`, `--ld-file` | `--alpha`, `--include-q`, `--rsq-cutoff`, `--adjust`, `--score-file` |
| `--ld-step` | Not carried (the retired parser validated it; no dispatch read it) |
| `--make-erm`, `--make-erm-alg`, `--make-erm-gz` | `erm`, `erm --algorithm`, `erm --output-format gz` |
| `--ecojo-slct`, `--ecojo-blup`, `--ecojo-p`, `--ecojo-collinear` | `ecojo select`, `ecojo blup`, `--p-cutoff`, `--collinearity` |
| `--simu-qt`, `--simu-cc <cases> <controls>` | `simu qt`, `simu cc <cases> <controls>` |
| `--simu-rep`, `--simu-hsq`, `--simu-k`, `--simu-causal-loci`, `--simu-seed`, `--simu-eff-mod`, `--simu-embayesb`, `--simu-ouput-causal` | `--rep`, `--hsq`, `--prevalence` (cc only), `--causal`, `--seed`, `--effect-model`, `--em-bayes-b`, `--output-causal` |
| `--make-bed` | `data make-bed` |
| `--freq`, `--freq-v1`, `--freqx` | `data freq` (v2 `.frq`), `data freq-v1` (legacy `.freq`), `data freq-x` |
| `--recode`, `--recode-nomiss`, `--recode-std` | `data recode`, `data recode --method nomiss`, `data recode --method std` |
| `--recodet [method]` | `data recode-transposed [--method]` |
| `--sum-geno-x` | `data sum-geno-x` |
| `--raw-files <list>`, `--raw-summary <file>` | `data raw-illumina <file-list> <summary>` |
| `--test-covar <template>` | `data test-covar <template>` (standalone diagnostic) |
| `--blup-snp <indi-blup-file>` | `blup-snp <indi-blup-file>` |
| `--hapmap-genet-dst` | `hapmap-distance <map-prefix> --bfile <prefix>` |
| `--thread-num <n>` | `--threads <n>` |
| `--out <prefix>` | `--out <prefix>` (required) |

`--fastGWA` and `--fastGWA-gram` were obsolete errors in the reference parser
and have no corresponding command. `--reml-bendV`, `--cojo-actual-geno`,
`--ld-step`, `--bfile2`, `--ssq` and `--dosage` were no-ops or dead entries in
the retired parser and are not carried over.

## Behavior notes

- Exactly one command and one subcommand run per invocation. The trigger
  precedence of the retired parser cannot be expressed.
- Options that cannot take effect on an action are usage errors instead of
  warnings: for example `--cojo-p` on `cojo joint`, `--mBAT-wind`-style
  modifiers on an action that does not own them, or `--dominance` with dosage
  input.
- `--window-kb` is in kb on every command that uses it; the runner performs
  the single conversion to bp.
- `--chr` is in `[1, 100]` on the shared slice; `--autosome-num` is in
  `[1, 100]` and defaults to 22.
- `reml univariate` also runs without `--grm`/`--mgrm` and then fits the null
  model (the legacy `--reml --pheno <file>`); the GRM-dependent modifiers such
  as `--grm-cutoff`, `--pred-rand`, `--cvblup`, `--lrt` and `--gxe` are usage
  errors in that run. `reml bivariate` requires a GRM.
- `--maf` is in `[0, 0.5]`; `--max-maf` is finite and in `(0, 0.5]` on every
  family that accepts both, and `--maf` may not exceed `--max-maf`.
- The [CLI family specifications](../adr/0003-typed-cli-family-specifications.md)
  are the complete per-command reference for options, defaults, artifacts and
  error contracts.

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
