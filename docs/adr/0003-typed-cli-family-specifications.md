# Typed CLI family specifications

**Status: implemented.** Every command in this file is a typed `gcta` entry. Raw `--flag` invocations (when `argv[1]` begins with `--` and is neither `--help`, `--version`, or `--config` nor prefixed with `--config=`) are translated onto these typed commands by `src/cli/RawTranslator.cpp` so raw scripts continue to run through the same typed parsers and runners. The pinned reference binary (build-time `GCTA_LEGACY_REFERENCE`, see [Differential reference binary](../development/dev.md#differential-reference-binary)) keeps the historical binary as the oracle of the differential tests. Typed runs are pinned to the reference's primary artifacts byte for byte, except for the deviations recorded in this file and in [Known issues](../development/known_issues.md); each command maps onto the options of the existing workflow or module under new names, and the typed CLI adds no scientific behavior beyond those documented deviations.

The machine-readable companion is `tests/cli_capability_ledger.json`, with one entry per ledger family named in the headings (commands, option ranges and defaults, raw-flag mappings, legacy interactions and ctest anchors). `tests/audit_cli_capability_ledger.py` (`ctest -R cli.capability_ledger.audit`) audits it and requires every command spelling of a family to appear here. The user-facing command tree and raw-flag migration table are in the [CLI guide](../user/cli_guide.md); the "Raw mapping" lines below summarize the retired triggers and modifiers of each family, and the ledger is the historical capability-audit baseline rather than the complete runtime raw-flag set. It omits raw pass-throughs such as `--device`/`--gpu-id` and individual entries can lag current raw handling, so `src/cli/RawTranslator.cpp` (`known_raw_flags`, `is_noop_flag` and `translate_raw_argv`) is the runtime authority for accepted raw spellings, translations and compatibility no-ops.

## Run contract

The contract is the same for every family unless a section says otherwise.

| Outcome | Exit | Log and data |
|---|---|---|
| `--help` on the root, a command or an action | 0 | no log is created |
| Parse or usage error: unknown or legacy-spelled option, missing required option or positional, value outside its range, conflicting options | 2 | no log is opened, no data is read |
| Runtime analysis or I/O failure | 1 | `<out>.log` keeps the existing diagnostic; ACAT writes no log |

- Exactly one command and one action run per invocation; the trigger precedence of the retired parser cannot be expressed.
- An option that cannot take effect on an action is a usage error, never a warning or a silent no-op; legacy no-ops are not carried.
- Option names are lower-kebab-case. A legacy family prefix is dropped when the command word already carries it (`--reml-alg` → `--algorithm`, `--mlma-subtract-grm` → `--subtract-grm`); established names without a prefix (`--pheno`, `--grm`, `--dc`) stay unchanged.
- Every explicit real value, including positional cutoffs and every member of a list option, must be finite: NaN and either infinity are usage errors.
- `--threads <n>` is an integer in `[1, 1000]` (ACAT has no `--threads` and does not configure threads). The effective thread count is `--threads` when given, otherwise `OMP_NUM_THREADS` when `std::stoi` parses a positive `int` from it, otherwise 1 (non-numeric, out-of-`int`-range or non-positive `OMP_NUM_THREADS` values fall back to 1). Every run that constructs `cli::RuntimeScope` (`src/cli/CliRuntime.cpp`: all commands except ACAT, never help or a usage error) overwrites `OMP_NUM_THREADS` with that count in the environment, calls `omp_set_dynamic(0)` and `omp_set_num_threads(count)`, and calls `numeric_backend::set_num_threads(count, explicit_request)` with `explicit_request` true exactly when the count came from `--threads` or a valid positive `OMP_NUM_THREADS`. On MKL, `set_num_threads` pins `count` with `MKL_Set_Num_Threads(count)` and `MKL_Set_Dynamic(0)`, overriding `MKL_NUM_THREADS` and `MKL_DYNAMIC`, only when `explicit_request` is true; a run that fell back to 1 calls neither MKL override and keeps MKL's own `MKL_NUM_THREADS`/`MKL_DYNAMIC` handling or the rewritten `OMP_NUM_THREADS=1`. On macOS 15+ Accelerate ignores `OMP_NUM_THREADS` and that `explicit_request` flag, so every run (`--threads`, valid `OMP_NUM_THREADS` or default 1 alike) calls `BLASSetThreading` with `BLAS_THREADING_SINGLE_THREADED` at count 1 and `BLAS_THREADING_MULTI_THREADED` above 1, and exports `VECLIB_MAXIMUM_THREADS=<count>` only when `VECLIB_MAXIMUM_THREADS` is unset (an existing value is never overwritten) to bound Accelerate's multi-threaded pool before its first BLAS call (`src/infra/backends/accelerate/numeric_backend.cpp`). `--verbose` prints the `Peak memory: <mem> GB; Virtual memory: <vmem> GB.` report after a successful run (on macOS, which records no peak virtual size, the virtual part reads `unavailable`), never for help or a usage error.
- `--config <file>` reads options from a TOML or INI-style file on every family. It may appear before or after the action; keys without a section apply to the selected action, `[section]` headers address the command tree, command-line options override file values, and an unreadable file or unknown key is a usage error before the log opens.
- A window named `--window-kb` is given in kb; exactly one layer, the runner or the owning analysis module, performs the single multiplication to bp.
- Every action that accepts `--device` (`grm build`, `grm pca`, `ld prune`, `ld score`, `ld matrix`, `mlma model`, `mlma loco`, `reml univariate` and `reml bivariate`) writes one information line to the terminal and the run's log once the selected backend has passed its start check: `Compute device: cpu (<processor name>)` or `Compute device: <cuda|metal> (gpu-id <n>: <device name>)`. The default `cpu` is reported like an explicit `--device cpu`; a name that cannot be read is `unknown`. A device that fails the start check writes no such line, and actions without `--device` write none.

## Shared option slices

The family parsers (`src/cli/NextOptions.cpp`, `src/cli/RemlOptions.cpp`) assemble their commands from these slices. A command accepts only the subset its section lists; every other spelling is a usage error.

| Slice | Options | Rules |
|---|---|---|
| PLINK and dosage input | `--bfile <prefix>`, `--mbfile <list>`, `--dosage-mach <dose> <info>`, `--dosage-mach-gz <dose> <info>`, `--dosage-beagle <dose> <info>` | exactly one source per command |
| BGEN and PGEN input | `--bgen <file>`, `--mbgen <list>`, `--pfile <prefix>`, `--bpfile <prefix>`, `--mpfile <list>`, `--mbpfile <list>`, `--sample <file>` | exactly one source; `--sample` is required beside `--bgen`/`--mbgen` and rejected beside every other source; PGEN sample sex comes from the `.psam` |
| Sample and marker filters | `--keep`, `--remove`, `--extract`, `--exclude` (ID files), `--chr <n>`, `--autosome`, `--autosome-num <n>`, `--maf <x>`, `--max-maf <x>`, `--update-ref-allele`, `--update-freq`, `--update-sex` (files) | `--chr` in `[1, 100]`; `--autosome-num` in `[1, 100]`, default 22; `--maf` finite in `[0, 0.5]`; `--max-maf` finite in `(0, 0.5]`; `--maf` cannot exceed `--max-maf`; filtering follows the existing loader order |
| Region and single-SNP filters | `--extract-snp <snp>`, `--exclude-snp <snp>`, `--extract-region-snp <snp> <kb>`, `--exclude-region-snp <snp> <kb>`, `--extract-region-bp <chr> <bp> <kb>`, `--exclude-region-bp <chr> <bp> <kb>` | `--extract-snp` xor `--extract-region-snp` and `--exclude-snp` xor `--exclude-region-snp`; region windows are integers in `[1, 100000]` kb and every given window must share one kb value; the bp chromosome is in `[1, 100]`; the four `*-region-*` spellings are usage errors with a dosage source, where only the single-SNP pair stays valid |
| Dosage quality | `--imput-rsq <x>`, `--update-imput-rsq <file>` | `--imput-rsq` finite in `[0, 1]`; both are usage errors without a dosage source |
| BGEN decoding | `--dosage-call`, `--hard-call-thresh <t>`, `--info <bound>` | `--dosage-call` turns the probability dosage `d` into hard calls (2 when `d > 1.5`, 0 when `d < 0.5`, otherwise 1); the threshold and the bound are finite in `[0, 1]`, the threshold defaults to 0.9 |
| GRM input | `--grm <prefix>`, `--mgrm <list>`, `--input-format <f>` | `--input-format` is `binary` (default) or `gz`; the legacy `--grm-bin`/`--mgrm-bin` and `--grm-gz`/`--mgrm-gz` spellings merge into these |
| GRM manipulation | `--grm-cutoff <x>`, `--grm-adj <x>`, `--dc <0\|1>`, `--update-sex <file>` | cutoff finite in `[0, 2]`; adjustment finite in `[0, 1]`; `--dc` requires `--update-sex` |
| Phenotype and covariates | `--pheno <file>`, `--mpheno <n>`, `--qcovar <file>`, `--covar <file>` | `--mpheno` is a 1-based column, default 1 |
| Runtime | `--out <prefix>`, `--threads <n>`, `--verbose` | `--out` is required wherever results are written |

PLINK input read through the legacy `GenotypeData` loader requires numeric `.bim` chromosome codes; a non-numeric label is a runtime data error with exit 1. The v2 `Marker`/`Geno` loaders map `X`, `Y`, `XY` and `MT` onto `--autosome-num + 1..4`; the family sections call out actions on that path.

## COJO (`cojo`)

    gcta cojo select [options]
    gcta cojo joint [options]
    gcta cojo cond <snp-list> [options]
    gcta cojo sblup <lambda> [options]

Input: exactly one of `--bfile`/`--mbfile`, the shared sample, marker, region and single-SNP, frequency-update and thread options, and `--summary-file <file>` (the legacy `--cojo-file`) and `--out` on every action. The runner fills `COJOWorkflow::Options` directly, including the summary-statistics frequency check of `--diff-freq`.

| Option | Range / values | Default | Config | Actions |
|---|---|---|---|---|
| `--method <m>` | `stepwise` \| `forward` \| `backward` | `stepwise` | `selection_algorithm_` = 0 / 1 / 2 | select |
| `--top-snps <n>` | integer `[1, 10000]` | unset | `top_snps_` | select |
| `--p-cutoff <p>` | `(0, 0.05]`; `(0, 1]` with `--method backward` | `5e-8` | `p_cutoff_` | select |
| `--collinearity <c>` | `[0.01, 0.99]` | `0.9` | `collinearity_` | select, joint, cond |
| `--window-kb <kb>` | integer `[100, 100000]` | `10000` | `window_size_` = kb × 1000 | all four |
| `--conditional-output-p <p>` | `[0, 1]` | unset (no filter) | `conditional_output_threshold_` | select, cond |
| `--diff-freq <x>` | finite `[0, 1]` | `0.2` | `frequency_threshold_` | all four |
| `--genomic-control <v>` | `auto` \| real `[1, 10]` | unset (off) | `genomic_control_`, `genomic_control_value_` (`auto` → −1) | select, joint, cond |
| `<snp-list>` | existing file | required | `given_snplist_file_` | cond |
| `<lambda>` | real `>= 0` | required | `sblup_lambda_` | sblup |

- `select`: `--top-snps` and `--p-cutoff` are mutually exclusive, because legacy `--cojo-top-SNPs` silently forced the working cutoff to 0.5 (the workflow still forces `p_cutoff_ = 0.5` when `top_snps_ >= 0`). `--method backward` rejects `--top-snps` and `--conditional-output-p`; the legacy `--cojo-backward --cojo-top-SNPs` run is `select --method backward --p-cutoff 0.5`.
- `joint` sets `operation_ = Select` with `joint_only_ = true` and rejects `--method`, `--p-cutoff`, `--top-snps` and `--conditional-output-p`; legacy `--cojo-joint --cojo-backward` is `select --method backward`.
- `cond` rejects `--method`, `--p-cutoff` and `--top-snps`.
- `sblup` (`operation_ = Sblup`) accepts only `--window-kb` beyond the shared slice: legacy SBLUP hard-dropped genomic control and never read collinearity, the p cutoff or the output threshold.
- `--window-kb` now enforces both bounds (legacy rejected only values above 100000) and `--conditional-output-p` is limited to `[0, 1]` (legacy accepted any real).
- Every action registers the shared single-SNP and region filters of the shared loader (PLINK input only). The reference applied them to every COJO mode, and the typed runs stay byte-identical: a window that removes every marker keeps the runtime error `no SNP is retained for analysis` with exit 1.
- `--diff-freq` is the documented legacy threshold of the summary-versus-reference allele-frequency check: a SNP is kept only when its summary frequency differs from the reference sample by strictly less than the threshold; one at or above it is dropped and listed in the seven-column `<out>.freq.badsnps` table. `--diff-freq 1` therefore does not switch the check off: it still drops a SNP whose frequencies are 0 and 1, and `--diff-freq 0` drops every SNP. If every SNP is dropped, the table is written and the run fails with `none of the SNPs in the GWAS summary data can be found in the genotype data.` The pinned reference rejects the flag and keeps its threshold at 0.2, so the default run stays byte-identical to it and the other values are pinned by typed-only behavioral assertions (`cli.typed_cojo.artifacts`, the `diff_freq_*` runs). `gwas-adj-pc` keeps the fixed 0.2 and runs the other frequency check, the one of `gsmr` and `mtcojo`.
- Not exposed: `actual_genotypes_` (always false).

| Action | Artifacts |
|---|---|
| `select`, stepwise or forward | `<out>.jma.cojo`, `<out>.ldr.cojo`, `<out>.cma.cojo` (restricted by `--conditional-output-p`) |
| `select --method backward`, `joint` | `<out>.jma.cojo`, `<out>.ldr.cojo` |
| `cond` | `<out>.given.cojo`, `<out>.cma.cojo` |
| `sblup` | `<out>.sblup.cojo` |

Side effects: a stepwise or forward selection that selects no SNP logs "No SNPs have been selected." and returns without writing its artifacts. Every action writes `<out>.badsnps` (allele mismatches) and `<out>.freq.badsnps` (a seven-column table with a header, one row per SNP whose frequency difference is at or above the `--diff-freq` threshold) when summary QC finds such SNPs; the table is written before the all-dropped runtime error.

Raw mapping: `--cojo-slct`/`--cojo-stepwise`, `--cojo-forward` and `--cojo-backward` → `select` with the matching `--method`; `--cojo-joint` → `joint`; `--cojo-cond <f>` → `cond <f>`; `--cojo-sblup <l>` → `sblup <l>`; `--cojo-file` → `--summary-file`; `--cojo-p` → `--p-cutoff`; `--cojo-collinear` → `--collinearity`; `--cojo-wind` → `--window-kb`; `--cojo-gc [v]` → `--genomic-control auto|<v>`; `--diff-freq` and the six region and single-SNP filters keep their names; `--cojo-top-SNPs` → `--top-snps`; `--restrict-output-pC` → `--conditional-output-p`; `--cojo-actual-geno` is omitted (legacy no-op).

On x86-64-v3, vectorized LD reductions can introduce off-diagonal correlation round-off around 1e-17. `analysis.cojo_matrix.joint_only`/`genomic_control` and `cli.typed_cojo.artifacts` keep byte identity as the primary check, with a fallback only for `.ldr.cojo` to a whole-table numeric comparison at `abs_tol=1e-12`; all other artifacts and the existing formula oracles stay unchanged.

Issue #18 is an intentional deviation from the pinned reference: when the smallest remaining conditional p-value is exactly zero, `select` breaks only that underflow tie by the largest absolute `bC/bC_se`, using a strict comparison so exact ties keep the first candidate; NaN cannot displace a valid candidate. Nonzero p-value ordering is unchanged. The typed-only `xy`/`yx`/`weak` reproductions in `analysis.cojo_matrix.select` use an independent Decimal one-covariate summary-regression oracle, and `analysis.cojo` covers the zero-p, NaN/infinity, exact-tie and rejected-candidate buffer-synchronization branches.

Issues #19 and #20 are intentional deviations in `.cma.cojo` only: stepwise and forward `select` recompute conditional statistics for every nonempty remaining set after selection and any final backward elimination, and a rejected insertion restores `inverse_ld_` with B/B_N. Selected sets, `.jma.cojo` and `.ldr.cojo` are unchanged, while `joint` and `select --method backward` remain outside the conditional-output path. Typed-only cases in `analysis.cojo_matrix.select`/`top_snps` cover the nine-SNP last-round collinearity rejection, top-SNPs and loose-p final backward output, and the equal selected/remaining size boundary; they compare every bC/bC_se/pC by SNP with `cond`, including an independent Decimal two-covariate matrix oracle. `analysis.cojo` pins exact inverse restoration after rejection.

Tests: `cli.cojo_cli`, `cli.typed_cojo.artifacts`, `cli.typed_cojo.errors`. Oracles: `analysis.cojo_matrix.*`, `analysis.cojo`, `workflow.cojo_joint`, `cli.typed_entry.contract`, `error.dosage_cojo_sblup`.

## Data (`data`)

    gcta data make-bed [options]
    gcta data freq [options]
    gcta data freq-v1 [options]
    gcta data freq-x [options]
    gcta data recode [options]
    gcta data recode-transposed [options]
    gcta data sum-geno-x [options]
    gcta data raw-illumina <file-list> <summary> [options]
    gcta data test-covar <template> [options]

`--out` is required. Every genotype-backed action takes exactly one source and the shared filters (`--chr` takes one value, or an inclusive range on `make-bed`, `freq`, `freq-x` and `recode-transposed`, with the upper end at most `autosome-num + 4`). The actions call the v2 `Geno` module, the shared `GenotypeData` loaders and writers, or `raw_illumina::convert` directly.

| Action | Sources | Backend | Artifacts |
|---|---|---|---|
| `make-bed` | `--bfile`, `--mbfile`, `--bgen`, a dosage pair | v2 `Geno` for PLINK and single-file BGEN; `GenotypeData::save_plink` for a dosage source or a legacy single-SNP/region filter | `.bed`, `.bim`, `.fam` |
| `freq` | PLINK, BGEN, PGEN | v2 `Geno::Frequency` | `.frq` |
| `freq-v1` | `--bfile`, `--mbfile`, a dosage pair | `GenotypeData::save_freq(false)` | `.freq` |
| `freq-x` | PLINK, BGEN, PGEN | `FrequencyX`: X chromosome pinned (`autosome-num + 1`), unknown-sex samples excluded | `.frq` |
| `recode` | `--bfile`, `--mbfile`, a dosage pair | `GenotypeData::save_x_mat(nomiss, std)` | `.xmat.gz` |
| `recode-transposed` | PLINK, BGEN, PGEN | v2 `RecodeRaw`/`RecodeNomiss`/`RecodeStd` | `.xmat` |
| `sum-geno-x` | `--bfile`, `--mbfile` only | `SumGenoX`: X chromosome pinned, genotypes summed by sex; `--maf`/`--max-maf` keep the markers whose `freq-x` frequency passes the threshold | `.sum` |
| `raw-illumina` | no genotype input | `raw_illumina::convert` | `.map`, `.ped` |
| `test-covar` | no genotype or phenotype input | `Covar` design-matrix diagnostic | `.log` only |

When the `sum-geno-x` MAF filter retains no marker, the action exits 0 and writes a header-only `.sum`, matching the empty-table behavior of `freq-x`; the filter does not turn the empty result into the generic `no SNP remains` error.

PLINK is `--bfile`/`--mbfile`; BGEN is `--bgen` or `--mbgen` with `--sample`; PGEN is `--pfile`, `--bpfile`, `--mpfile` or `--mbpfile`; a dosage pair is `--dosage-mach`, `--dosage-mach-gz` or `--dosage-beagle` with their dosage and information files. The data actions follow the shared loader rule above: `freq-v1`, `recode` and a PLINK `make-bed` forced onto `GenotypeData` by a legacy single-SNP/region filter require numeric codes; the v2 actions through `Marker::read_bim` map `X`/`Y`/`XY`/`MT` instead. Two boundaries are deliberate rejections, pinned by `cli.typed_data.artifacts` and `cli.typed_data.errors`: `make-bed` accepts a single-file `--bgen` only (the reference's `--mbgen` make-bed output is corrupt and its raw PGEN make-bed runs produced no valid artifacts), and `sum-geno-x` stays PLINK-only (the reference's BGEN/PGEN products are wrong).

| Option | Range / values | Default | Actions |
|---|---|---|---|
| `--bim <file>`, `--fam <file>` | override the `.bim`/`.fam` component of a single `--bfile`; usage errors beside `--mbfile` | unset | make-bed, freq, freq-x, recode-transposed, sum-geno-x |
| `--pheno <file>`, `--mpheno <n>` | load phenotypes and drop samples missing them; `--mpheno` is the 1-based column and requires `--pheno` | column 1 | the same five actions |
| `--geno <rate>` | finite `[0, 1]` minimum per-SNP call rate | 1 | freq, freq-x, recode-transposed |
| `--method <m>` | `raw` \| `nomiss` \| `std` | `raw` on recode, `nomiss` on recode-transposed | recode, recode-transposed |
| `--extract-snp`, `--exclude-snp <snp>` | legacy single-SNP include and exclude (shared region-filter slice) | unset | make-bed, freq-v1, recode |
| `--extract-region-snp`, `--exclude-region-snp <snp> <kb>` | window integer `[1, 100000]` kb | unset | make-bed, freq-v1, recode |
| `--extract-region-bp`, `--exclude-region-bp <chr> <bp> <kb>` | chromosome `[1, 100]` | unset | make-bed, freq-v1, recode |
| `--gencall <x>` | finite `[0, 1]` minimum GenCall score | 0.7 | raw-illumina |
| `--qcovar`, `--covar`, `--rcovar`, `--envir <file>`; `--covar-maxlevel <n>` | covariate slices; maxlevel integer `[1, 1000]` | unset | test-covar |

- The metadata slice (`--bim`, `--fam`, `--pheno`, `--mpheno`) exists on the five v2-backed actions only: `make-bed` rejects it once a dosage source, a BGEN source or a legacy single-SNP/region filter forces the legacy backend, and `freq-v1`/`recode` never offer it.
- A single-SNP spelling and its `*-region-snp` alternative are mutually exclusive. The loader keeps one region window per side, `extract_region_wind_` and `exclude_region_wind_`, as the reference does: a window named on one side never widens the other side's single-SNP spelling. Every region window on a command must still use the same kb value; differing windows are a usage error, where the reference applies each side's window. On `make-bed`, a two-value `--chr` range with any single-SNP or region filter is a usage error. The six filters live in the shared `RegionFilterOptions` slice (`src/cli/NextOptions.cpp`), so every PLINK-backed family that registers them shares one registration and validation; on `data` they stay limited to `make-bed`, `freq-v1` and `recode`, and on `make-bed` with a BGEN source they are usage errors because the v2 converter has no region filters and BGEN has no `GenotypeData` path.
- The dosage loaders have no chromosome or region handling: `--chr`, `--autosome` and the four region windows are usage errors with a dosage source, while `--extract-snp`/`--exclude-snp` stay available. `--method std` with a dosage source, a legacy runtime error, is a usage error.
- The BGEN-backed actions (`make-bed`, `freq`, `freq-x`, `recode-transposed`) accept the BGEN decoding slice plus `--dc <-1|0|1>` (equal variance, none, full).
- `freq-x` and `sum-geno-x` pin the X chromosome and exclude unknown-sex samples; explicit `--chr`/`--autosome` are usage errors on both. `freq` writes the v2 `.frq`; `freq-v1` is not an alias of `freq` but the legacy `.freq` writer, which also carries every dosage run.
- `test-covar <template>` reads the sample-ID template that fixes the design rows, prints the raw and mapped design matrices to the console and writes nothing but the log; without any covariate slice it logs the warning "no covariate data is available for --test-covar." and exits 0 (warning-only diagnostic). The joint `fastgwa lr --test-covar` diagnostics stay on the fastGWA command.
- `raw-illumina` takes `<file-list>` (the legacy `--raw-files`) and `<summary>` (the legacy `--raw-summary`, now required) as positionals and accepts no genotype filter.
- Not carried: `--bfile2` (no loader read it; not a two-dataset merge), `--ssq` (`calcu_mu` ignores its parameter), `--dosage` (an opaque parser entry without a consumer) and `--bed` (listed by the v2 parser without a BED loader).

Raw mapping: `--make-bed`, `--freq`, `--freq-v1`, `--freqx`, `--sum-geno-x`, `--recode`, `--recodet` and `--test-covar` → the same-named actions; `--recode-nomiss`/`--recode-std` → `recode --method nomiss|std`; `--raw-files`/`--raw-summary` → the two positionals of `raw-illumina`; `--gencall`, `--bgen`, `--mbgen`, `--pfile`, `--mbpfile`, `--sample`, `--dosage-call`, `--hard-call-thresh`, `--info` and `--geno` keep their names on the actions that accept them.

Tests: `cli.data_cli`, `cli.typed_data.artifacts`, `cli.typed_data.errors`, `covar.na_filtering`, `covar.qcovar`. Oracles: `geno.decoding`, `geno.freqx`, `geno.freqx_maf`, `geno.freqx_max_maf`, `geno.freq_x_filtered`, `geno.sum_x`, `format.make_bed`, `format.make_bed_dense`, `format.mach_make_bed`, `format.mach_gz_make_bed`, `format.mach_recode`, `format.mbfile`, `format.raw_modern`, `format.raw_old`, `covar.covar`, `covar.rcovar`, `covar.envir`, `covar.single_level`, `pheno.matrix.covar_errors`, `pheno.matrix.covar_headers`, `pheno.matrix.test_covar_without_data`, `error.chr_filter`, `error.freqx_no_x`, `error.raw_snp_mismatch`, `error.truncated_bed`.

## GRM (`grm_build`, `grm_input`, `grm_v2`)

    gcta grm build [options]
    gcta grm convert --grm <prefix> --out <prefix> [options]
    gcta grm write (--grm <prefix> | --mgrm <list>) --out <prefix> [options]
    gcta grm merge --mgrm <list> --out <prefix> [options]
    gcta grm align --mgrm <list> --out <prefix> [options]
    gcta grm prune-big-k --grm <prefix> --threshold <x> --out <prefix> [options]
    gcta grm pca [pcs] (--grm <prefix> | --mgrm <list>) --out <prefix> [options]
    gcta grm cutoff --grm <prefix> --grm-cutoff <x> --out <prefix> [options]
    gcta grm singleton <cutoff> --grm <prefix> --out <prefix> [options]
    gcta grm unify --mgrm <list> --out <prefix> [options]
    gcta grm subtract --mgrm <list> --out <prefix> [options]

`--out` is required and `--threads` is accepted on every action. Every action that reads GRM files takes exactly one of `--grm` or `--mgrm`; both or neither is a parse-time error. The ledger spellings of the two positional commands are `grm pca <pcs>` (the count is optional) and `grm singleton <cutoff>`.

### `grm build` (`grm_build`, `grm_v2`)

Input is exactly one genotype source: `--bfile`, `--mbfile`, a MACH/BEAGLE dosage pair, `--bgen`/`--mbgen` with `--sample`, or a PGEN prefix or list, plus the shared filters and `--update-sex`. PLINK and dosage input run `GRMConstructionWorkflow`; BGEN/PGEN input and any `--part`/`--sparse-cutoff` modifier select the v2 BLAS builder (`GRM::ConstructionOptions`).

| Option | Range / values | Default | Config | Mode |
|---|---|---|---|---|
| `--algorithm <a>` | `0` \| `1` | `0` | `method_` (0 VanRaden, 1 Yang et al.); v2: `algorithm_` | both |
| `--dominance` | flag | off | `dominance_`; writes the `.d.grm` set | both |
| `--xchr` | flag | off | `xchr_`; needs `--update-sex` | both |
| `--inbred` | flag | off | `inbred_` | workflow |
| `--f3-diagonal` | flag | off | `diagonal_f3_` | workflow |
| `--output-format <f>` | `binary` \| `gz` | `binary` | `output_binary_` | workflow |
| `--subpopulation-file <file>` | file | unset | `subpopulation_file_` | workflow |
| `--rm-high-ld <x>` | real, `(0, 1)` exclusive | unset (−1) | `GenotypeData` construction cutoff | workflow |
| `--device <cpu\|cuda\|metal>` | `cpu`, `cuda`, `metal` | `cpu` | `ExecutionContext::backend` (`cuda` requires `GCTA_ENABLE_CUDA=ON`; `metal` uses Apple Metal/MPS FP32 on macOS when `GCTA_ENABLE_METAL=ON`; both work in dense and partitioned/BGEN/PGEN v2 builds) | both |
| `--gpu-id <n>` | integer ≥ 0 | `0` | `ExecutionContext::device_id` (requires `--device cuda` or `--device metal`) | both |
| `--part <total> <index>` | two integers `>= 1`, `index <= total` | unset | `num_parts_`, `part_` | v2 |
| `--sparse-cutoff [<x>]` | bare flag or one finite real | `0.05` (bare) | `sparse_`, `sparse_cutoff_` | v2 |
| `--geno <rate>` | finite `[0, 1]` | `1.0` | `geno_rate_` | v2 |
| `--autosome-num <n>` | integer `[1, 100]` | `22` | shared input slice | v2 |
| `--xchr-dc <0\|1>` | `0` none, `1` full | unset (−1) | `dosage_compensation_`; requires `--xchr` | v2 |

- `--xchr` and `--dominance` are mutually exclusive; legacy hard-errored at runtime after the log opened.
- On v2 X construction, `--dc` is the raw-compatible alias of `--xchr-dc`: an explicit typed alias takes precedence, otherwise `--dc` supplies the value. Matching values may be repeated; conflicting values are a usage error. With neither option, dosage compensation stays at the equal-variance default (−1).
- `--f3-diagonal` keeps the binary writer and `--f3-diagonal --output-format gz` selects the gzip writer; legacy resolved the pair by trigger order.
- `--subpopulation-file` standardizes within subpopulations for algorithm 0 only; algorithm 1 silently keeps the whole-sample standardization, as in legacy.
- v2 mode (`--part` or `--sparse-cutoff`) rejects `--inbred`, `--f3-diagonal`, `--subpopulation-file`, `--rm-high-ld` and `--output-format gz`; `--geno`, `--autosome-num` and `--xchr-dc` are usage errors without v2 mode; `--gpu-id` requires `--device cuda` or `--device metal`. Invalid partition geometry is rejected at parse time. `--part` and `--sparse-cutoff` are usage errors with a dosage source, whose workflow builds one complete GRM.
- `grm build` also registers the shared region and single-SNP filters. The legacy PLINK workflow applies all six; the dosage branch applies only `--extract-snp`/`--exclude-snp` (the four region windows are usage errors there), and the v2 builder never read any of them, so every one of the six is a usage error with `--part`, `--sparse-cutoff`, BGEN or PGEN input.
- `--device cuda` is checked when the command starts, before any output file exists; `grm pca`, `ld matrix` and `reml` run the same check. A build without `GCTA_ENABLE_CUDA`, a host without a device or an out-of-range `--gpu-id` exits 1 with the log only.
- `grm build` and `grm pca` write the Run-contract `Compute device:` line once the device passes its check; for `grm build` with dosage or non-v2 PLINK input that check keeps its place after genotype reading, so the line is written after the genotypes have been read, while `grm build` in v2 mode completes the device check and writes the line before `GRM::process_construction`.
- v2 chromosome rule: an additive or dominance run pins the autosome span and keeps an explicit `--chr` only inside `1..--autosome-num`; an X-chromosome run keeps the explicit selections; `--autosome` with an `--chr` outside the autosomes is a usage error (legacy resolved it by argv order).
- `--sparse-cutoff` has no range beyond finiteness: the legacy spelling compares raw GRM values against it.
- BGEN and PGEN GRM builds clear each marker's missing mask before decoding, so pairwise non-missing counts stay exact across marker blocks; the pinned reference accumulated masks across blocks once missing calls met a second block (K29), so an 1,100-marker BGEN/`--mbgen`/PGEN fixture with missing calls is pinned by `check_multi_block_missing_grm` against Python rather than by the reference differential.

| Variant | Artifacts, with `<out>` the `--out` prefix |
|---|---|
| default | `<out>.grm.bin`, `<out>.grm.N.bin`, `<out>.grm.id` |
| `--output-format gz` | `<out>.grm.gz`, `<out>.grm.id` |
| `--dominance` | the same sets with the `.grm` stem replaced by `.d.grm` |
| `--part` | the same sets under `<out>.part_<total>_<index>` (12/1 writes `<out>.part_12_01.grm.bin`); the index is zero-padded to the decimal width of `<total>` |
| `--sparse-cutoff` | `<out>[.part_<total>_<index>].grm.sp` and `.grm.id`; no dense artifacts |

The partition suffix is appended to the output prefix before the logger opens, so the log and every artifact carry it.

### GRM input operations (`grm_input`, `grm_v2`)

| Action | Input | Also accepts | Writes |
|---|---|---|---|
| `convert` | `--grm` | `--input-format`, `--output-format` | binary `.grm.bin`/`.grm.N.bin`/`.grm.id`, or gzip `.grm.gz`/`.grm.id` |
| `write` | `--grm` or `--mgrm` | `--input-format`, `--output-format`, `--keep`, `--remove`, `--grm-cutoff`, `--grm-adj`, `--dc`, `--update-sex` | as `convert` |
| `merge` | `--mgrm` | `--input-format`, `--output-format` | as `convert`: the common-sample weighted GRM |
| `align` | `--mgrm` | `--input-format` | `<source>.aligned.grm.bin`, `.aligned.grm.N.bin`, `.aligned.grm.id` beside every input |
| `prune-big-k` | `--grm` | `--threshold` (required), `--input-format`, `--output-format`, `--keep`, `--remove` | as `convert`, or the v2 sets below |
| `pca` | `--grm` or `--mgrm` | `[pcs]`, `--input-format`, `--keep`, `--remove`, `--grm-cutoff` | `<out>.eigenval`, `<out>.eigenvec` |
| `cutoff` | `--grm` (binary) | `--grm-cutoff` (required), `--keep`, `--remove`, `--cutoff-detail` | `<out>.grm.bin`, `.grm.N.bin`, `.grm.id`; `--cutoff-detail` adds `.family.txt` and `.singleton.txt` |
| `singleton` | `--grm` (binary) | `<cutoff>` (required), `--keep`, `--remove` | `<out>.family.txt`, `<out>.singleton.txt`; no GRM or `.grm.id` |
| `unify` | `--mgrm` (binary) | `--keep`, `--remove` | `<out-dir>/<name>_<out-basename>.grm.id` and `.grm.bin` per input; no count file |
| `subtract` | `--mgrm`: exactly two binary GRMs | none | `<out>.grm.bin`, `.grm.N.bin`, `.grm.id` |

`--input-format` and `--output-format` are `binary` (default) or `gz`; `--grm-cutoff` is finite in `[0, 2]`, `--grm-adj` in `[0, 1]`, `--threshold` in `[0, 1]`, and `--dc` is `0` or `1`.

- `convert`, `merge` and `align` take their one input through the declared spelling only; the opposite spelling is rejected.
- `write` maps onto `grm_workflow::Operation::Write` in the unchanged order: read or merge, keep, remove, relatedness cutoff, sex update, sampling-error adjustment, dosage compensation, subset, write. It rejects at parse time a multi-GRM input with `--grm-cutoff` (legacy silently suppressed the cutoff) and `--dc` without `--update-sex`.
- A multi-GRM `write` or `pca` merges over the common samples first, and the later steps index the merged matrix in that order. The pinned reference indexed it by the position in the first GRM's IDs, which wrote the wrong relationships for a keep or remove list, and accepted a list with nothing in common when a later GRM shared IDs with the first; this is a recorded deviation from the reference. `cli.typed_grm.operations` therefore checks its multi-GRM `write` row against the count-weighted oracle of the inputs, and `grm.mgrm_write` and `error.mgrm_list` cover keep, remove, the disjoint list and a duplicate ID in a later GRM.
- `merge` applies no sample filters; a filtered or manipulated merge is `grm write --mgrm`.
- `align` output is always binary and `--out` names the run log only. The module errors on a list with no common individual and on duplicate IDs inside any input.
- `prune-big-k` without `--sparse`/`--set-value` is the dense single-threshold `GRMWorkflow` path (also reached by one-value raw `--make-bK <t>`): off-diagonal values below the threshold become zero and the diagonal is retained. Raw `--save-ram` is not a `--threshold` mapping but a context-limited compatibility no-op (see Raw mapping below).
- `pca`: `pcs` is a positive integer, default 20, capped at the sample count when writing. A multi-GRM input rejects `--grm-cutoff` at parse time. `--device cpu|cuda` (default `cpu`) and `--gpu-id <n>` (requires `--device cuda`) select CPU (`infra::symmetric_eigen`) or cuSOLVER (`cusolverDnDsyevd`) eigendecomposition. `--grm-adj`, `--dc`, `--update-sex` and `--output-format` are rejected because the legacy PCA mapping discarded them. Production does not normalize eigenvector signs: new and old files are byte-exact at each thread count, and only the cross-thread eigenvector comparison normalizes whole-column signs.
- `cutoff` and `singleton` use the v2 `GRM::cut_rel`; `cutoff` copies `<out>.grm.N.bin` only when the input carries a count file (skipped with a warning otherwise). The input and output prefixes must differ for both.
- `unify` and `subtract` use the v2 `GRM::unify_grm` and `GRM::subtract_grm`. `subtract` requires identical ordered IDs and count files and is not the MLMA `--subtract-grm`; align the sample sets beforehand with `grm unify` or subset them with `grm write`.

`grm prune-big-k` enters the v2 `GRM::prune_fam` pruner (`GRM::BigKOptions`) only with `--sparse` or `--set-value`. The required `--threshold <x>` (finite `[0, 1]`) doubles as the v2 pruning cutoff, like the first value of the legacy `--make-bK`/`--make-bK-sparse`.

| Option | Range / values | Default | Effect |
|---|---|---|---|
| `--sparse` | flag | off | writes `<out>.grm.sp` (`id1`, `id2`, value rows) and `<out>.grm.id` |
| `--set-value <v>` | one finite real | unset | retained pairs carry this value; without `--sparse` writes the dense `.grm.bin`/`.grm.N.bin`/`.grm.id` set |

`--sparse` and `--set-value` compose (the legacy two-value `--make-bK-sparse` form). `--sparse` rejects any explicit `--output-format`; v2 mode rejects `--input-format gz` and a `--grm` prefix equal to `--out`; `--set-value` without `--sparse` rejects `--output-format gz`.

Raw mapping, construction: `--make-grm-v1`/`--make-grm-bin` → `grm build`; `--make-grm-gz` → `--output-format gz`; `--make-grm-alg` → `--algorithm`; `--make-grm-f3` → `--f3-diagonal`; `--make-grm-d-v1`/`-d-bin`/`--dominance` → `--dominance`; `--make-grm-d-gz` → `--dominance --output-format gz`; `--make-grm-xchr`/`-xchr-bin` → `--xchr`; `--make-grm-xchr-gz` → `--xchr --output-format gz`; `--make-grm-inbred`/`-inbred-bin` → `--inbred`; `--make-grm-inbred-gz` → `--inbred --output-format gz`; `--sub-popu` → `--subpopulation-file`; `--rm-high-ld` unchanged; `--extract-snp`, `--exclude-snp`, `--extract-region-snp`, `--exclude-region-snp`, `--extract-region-bp` and `--exclude-region-bp` keep their names. The bare `--make-grm` and `--make-grm-xchr` triggers also selected the v2 builder in the reference; their dense v2 roles are `grm build --part 1 1` and `grm build --xchr --part 1 1`. Raw full-sample selection preserves the unsuffixed artifact names, while the typed `--part 1 1` spelling keeps its partition suffix. Gzip, inbred, F3, subpopulation, high-LD removal, dosage input or any of the six region filters keeps the older construction workflow; BGEN/PGEN, sparse output and an explicit partition select v2 independently.

Raw mapping, v2: `--make-grm-part` → `--part`; `--make-grm-d-part` → `--part --dominance`; `--make-grm-xchr-part` → `--part --xchr`; `--make-grm-d` → `--dominance --part 1 1`; `--sparse-cutoff` unchanged; `--make-bK-sparse <t> [<v>]` → `--threshold <t> --sparse [--set-value <v>]`; the two-value `--make-bK <t> <v>` → `--threshold <t> --set-value <v>`; the construction role of `--dc` → `--xchr-dc`. `--noblas`, `--num-vec` and `--trace-exact` are evidenced no-ops and are omitted.

Raw mapping, input operations: `--grm[-bin]`/`--mgrm[-bin]` → `--grm`/`--mgrm`; `--grm-gz`/`--mgrm-gz` → `--input-format gz`; `--grm-cutoff-v1` → `--grm-cutoff`; `--grm-align` → `grm align`; `--pca` → `grm pca`; one-value `--make-bK <t>` → the dense `prune-big-k --threshold <t>`; raw `--save-ram` is a compatibility no-op — ignored without a value beside `--ld` (LD blocks) or `--make-bK`/`--make-bK-sparse` (GRM big-K), never launching an analysis by itself, and in other raw contexts passed through to the typed parser, which rejects it; `--grm-singleton <x>` → `grm singleton <x>`; `--cutoff-detail`, `--unify-grm` and `--subtract-grm` keep their roles on `cutoff`, `unify` and `subtract`.

Raw `--grm <prefix> --grm-cutoff <x>` alone selects the streaming v2 `cutoff`. When the same invocation also has write modifiers (`--grm-adj`, `--dc`, `--update-sex`, `--grm-gz` or `--mgrm*`), it selects the full `write` workflow instead of rejecting those modifiers on `cutoff`. With no `--make-grm` trigger, the reference exits 0 without artifacts for these modifier combinations; producing the independently pinned typed `write` artifacts is an intentional deviation, not a pinned-reference byte comparison. Multi-GRM cutoff remains a usage error.

Tests: `cli.grm_cli`, `cli.grm_input_cli`, `cli.typed_grm.artifacts`, `cli.typed_grm.errors`, `cli.typed_grm.operations`, `cli.typed_grm.operation_errors`, `cli.typed_grm.v2_artifacts`, `cli.typed_grm.v2_errors`. Oracles: `grm.standard`, `grm.weighted`, `grm.missing`, `grm.threads`, `grm.xchr`, `grm.dominance`, `grm.subpopulation`, `grm.keep_remove`, `grm.partitions`, `grm.sparse`, `grm.prune_value`, `grm.cutoff_without_counts`, `analysis.grm_matrix.*`, `analysis.pca_oracle`, `workflow.fst`, `format.mbfile`, `error.grm_partitions`, `cli.v2_flags.partitions`, `cli.typed_entry.contract`. The PGEN X-chromosome construction drifted scientifically between HEAD and the pinned reference (K22 in [Known issues](../development/known_issues.md)); the PGEN X row of `cli.typed_grm.v2_artifacts` is pinned by the independent numerical oracle, not by a byte comparison.

## REML (`reml_univariate`, `reml_bivariate`)

    gcta reml univariate [options]
    gcta reml bivariate <traits> [options]

`<traits>` is optional: no positions analyses traits 1 and 2, exactly like the bare legacy `--reml-bivar`; `reml bivariate 3 1` analyses columns 3 and 1. When given, exactly two integers `>= 1` and different are accepted; one position, equal positions or a non-positive position is a usage error.

Input: the bivariate action takes exactly one of `--grm`/`--mgrm`; the univariate action takes none or exactly one, and without a GRM it fits the null model *y = Xb + e* like the documented legacy `--reml --pheno <file>`. Required on both actions: `--out` and `--pheno`. Neither action reads PLINK genotypes (`--bfile` is an unknown option). Both register the full GRM input and manipulation slice; `--qcovar` and `--covar` are shared, while `--mpheno` exists on the univariate action only. The runner (`src/cli/VarianceRunners.cpp`) feeds `univariate_reml_workflow::Options` or `bivariate_reml_workflow::Options` directly.

Solver options (`RemlSolverOptions`, both actions):

| Option | Range / values | Default | Config |
|---|---|---|---|
| `--algorithm <a>` | `0` \| `1` \| `2` | `0` | `reml_method_` (0 AI-REML, 1 Fisher-scoring, 2 EM) |
| `--maxit <n>` | integer `[1, 10000]` | `100` | `max_iterations_` |
| `--priors <v...>` | one or more finite reals in `[-10, 1]` | unset | `prior_proportions_` |
| `--priors-var <v...>` | one or more finite reals, negative allowed | unset | `prior_variances_` |
| `--fixed-var <v...>` | one or more finite reals | unset | `prior_variances_` with `fixed_variance_ = true` |
| `--no-constrain` | flag | off | `no_constraint_` |
| `--inversion <m>` | `0`–`5` | `0` | `inversion_.method_` (0 default LLT, 1 LLT, 2 LU, 3 QR, 4 fallback QR, 5 SVD) |
| `--diag-adj <m>` | `0`–`2` | `0` | `inversion_.diagonal_adjustment_` (0 none, 1 diagonal value, 2 bending) |
| `--diag-mul <x>` | finite real | `0.01` | `inversion_.diagonal_multiplier_` |
| `--force-converge`, `--allow-no-converge`, `--amzvc` | flags | off | `force_converge_`, `no_converge_`, `allow_constrained_run_` |
| `--pred-rand` | flag | off | `predict_random_effects_` |
| `--cvblup` | flag | off | `cross_validation_`; univariate only, a usage error on the bivariate action |
| `--est-fix`, `--est-fix-varcov` | flags | off | `estimate_fixed_effects_`, `estimate_fixed_effect_variance_` |
| `--device <cpu\|cuda>` | `cpu`, `cuda` | `cpu` | `inversion_.execution_context_.backend` (`cuda` runs Cholesky $V^{-1}$ through cuSOLVER; rejected with `--within-family` or `--inversion > 1`; a V that is not positive definite is inverted with LU on the CPU and each such inversion logs a warning) |
| `--gpu-id <n>` | integer ≥ 0 | `0` | `inversion_.execution_context_.device_id` (requires `--device cuda`) |

Univariate-only options:

| Option | Range / values | Default | Config |
|---|---|---|---|
| `--no-lrt` | flag | off; on for `--mgrm` | `no_likelihood_ratio_test_` |
| `--lrt <n...>` | integers `>= 1` | unset (reduced model drops component 1) | `reduced_component_drop_`; re-enables the test `--mgrm` turns off |
| `--bending`, `--diag-one` | flags | off | `bending_`, `unit_diagonal_` |
| `--within-family` | flag | off | `within_family_` |
| `--gxqe <file>`, `--gxe <file>`, `--res-diag <file>` | files | unset | `quantitative_environment_file_`, `environment_file_`, `weight_file_` |
| `--prevalence <x>` | real, `(0, 1)` exclusive | unset (−2) | `prevalence_` |

Bivariate-only options:

| Option | Range / values | Default | Config |
|---|---|---|---|
| `--prevalence <v> [<v2>]` | one or two finite reals in `[0, 1]` inclusive | unset (−2) | `prevalence_`, `second_prevalence_`; one value fills both |
| `--ignore-residual-covariance` | flag | off | `ignore_residual_covariance_` |
| `--fixed-correlation <v...>` | one or more finite reals in `[-1, 1]` | unset | `fixed_correlation_values_`; truncated to one value per GRM |
| `--no-correlation-constrain` | flag | off | `no_correlation_constraint_` |

- Both actions: `--dc` requires `--update-sex`; `--priors-var` and `--fixed-var` are mutually exclusive (legacy concatenated the lists); on the univariate action `--pred-rand` and `--cvblup` are mutually exclusive (legacy silently dropped `--reml-pred-rand`; `--cvblup` writes the superset); `--est-fix-varcov` implies `--est-fix`; `--force-converge` and `--allow-no-converge` combine freely.
- Univariate: `--no-lrt` and `--lrt` are mutually exclusive. The likelihood-ratio test runs by default on a single GRM and is off by default for `--mgrm`, independent of flag order.
- Univariate without a GRM input: the GRM-dependent modifiers `--grm-cutoff`, `--grm-adj`, `--dc`, `--update-sex`, `--input-format`, `--gxe`, `--pred-rand`, `--cvblup`, `--lrt`, `--no-lrt`, `--bending`, `--diag-one` and `--within-family` are usage errors. They had no effect on the legacy null model, which dropped `--gxe`, `--reml-pred-rand` and `--cvblup` with a warning and ignored the rest; `--keep`/`--remove`, `--qcovar`/`--covar`, `--gxqe`, `--res-diag`, `--prevalence`, `--est-fix`/`--est-fix-varcov` and the solver options keep their effect. `<out>.hsq` then reports `V(e)` and `Vp` only, byte-identical to the reference.
- Rules that legacy enforced at runtime or not at all are parse-time rejections now: `--grm` xor `--mgrm` (legacy let `--mgrm` silently suppress `--grm`), `--grm-cutoff` in `[0, 2]` (legacy accepted `[-1, 2]` and silently reset other values), `--inversion` in `{0..5}` and `--diag-adj` in `{0, 1, 2}` (legacy accepted any integer), and the required `--pheno` (legacy failed after the log opened).
- Bivariate: the legacy "all zero or all non-zero" check of `--reml-bivar-lrt-rg` was dead code, so any `[-1, 1]` list stays accepted; the likelihood-ratio test is always off (the workflow has no matching fields); a `--mgrm` list whose GRMs disagree on sample count is still a runtime error with exit 1; `--cvblup` is a usage error, because the bivariate workflow has no cross-validation step (legacy disabled the option with a warning and the pinned reference segfaulted on it).
- `--reml-bendV` (legacy no-op) and `--reml-detail` (a fastGWA option) are not carried.
- Both `reml univariate` and `reml bivariate` write the Run-contract `Compute device:` line once the selected device passes `require_backend` (default `cpu` included).

Artifacts: `<out>.hsq` every run, extended with the fixed-effect rows by `--est-fix`/`--est-fix-varcov`; `<out>.indi.blp` with `--pred-rand`; `<out>.indi.cvblp` with `--cvblup` (univariate).

Raw mapping: `--reml` → `reml univariate`; `--reml-bivar [t1 t2]` → `reml bivariate [t1 t2]`; `--reml-{pred-rand, est-fix, est-fix-varcov, alg, no-constrain, priors, priors-var, fixed-var, no-lrt, lrt, maxit, force-converge, allow-no-converge, amzvc, bending, diag-one, diagV-adj, diag-mul, inv-mtd, res-diag, wfam}` → `--{pred-rand, est-fix, est-fix-varcov, algorithm, no-constrain, priors, priors-var, fixed-var, no-lrt, lrt, maxit, force-converge, allow-no-converge, amzvc, bending, diag-one, diag-adj, diag-mul, inversion, res-diag, within-family}`; `--cvblup`, `--prevalence`, `--gxe` and `--gxqe` keep their names; `--reml-bivar-prevalence` → `--prevalence`; `--reml-bivar-nocove` → `--ignore-residual-covariance`; `--reml-bivar-lrt-rg` → `--fixed-correlation`; `--reml-bivar-no-constrain` → `--no-correlation-constrain`.

Deviations from the pinned reference are recorded rather than normalized: the bivariate action rejects `--cvblup`, which legacy disabled with a warning and the pinned reference segfaulted on; for the multi-GRM non-zero fixed-rG scenario the current binary differs from the reference (which predates the fixed-correlation bounds fix), so that differential requires only current old/new byte identity; and on bivariate REML `--grm-adj` and `--dc` write both triangles of the GRM, whereas the reference adjusted only the lower triangle and made V asymmetric, so those two modifiers are excluded from the bivariate `filters_covar` differential and pinned by the independent Python oracle `check_bivariate_adjustment_oracle` instead.

Tests: `cli.reml_cli`, `cli.typed_reml.univariate`, `cli.typed_reml.bivariate`, `cli.typed_reml.errors`. Oracles: `analysis.reml_grid.*`, `analysis.reml_matrix.*`, `analysis.prevalence_oracle.univariate`, `workflow.bivar_reml`.

## HE regression (`he`)

    gcta he univariate [options]
    gcta he bivariate <traits> [options]

Input: exactly one of `--grm`/`--mgrm`, read as binary GRM streams only: there is no `--input-format` and the gz spellings are rejected. Required: `--out` and `--pheno`. Also accepted: `--keep`, `--remove`, `--threads`, and `--mpheno <n>` (integer `>= 1`, default 1) on the univariate action only. The bivariate trait pair follows the REML rule and `he bivariate` rejects `--mpheno`. The runner calls `he_analysis::run_univariate` or `he_analysis::run_bivariate` with `grm_file_`/`multi_grm_`, `phenotype_file_`, `selected_trait_`/`second_trait_` (default 1 and 2), the filters and the output prefix.

- Not offered: the GRM manipulation options, `--qcovar`/`--covar`, `--prevalence` and every REML or MLMA spelling; all are unknown options.
- Raw mapping: `--HEreg` → `he univariate`; `--HEreg-bivar [t1 t2]` → `he bivariate [t1 t2]`; `--grm-bin`/`--mgrm-bin` merge into `--grm`/`--mgrm`.
- Preserved: the bivariate cross-trait diagonal correction compares list positions, not GRM individuals (K9 in [Known issues](../development/known_issues.md)), and a `--mgrm` list whose GRMs disagree on sample count is still a runtime error with exit 1.

Artifacts: `<out>.HEreg` every run, the HE-CP and HE-SD proportion table for the univariate and the HE-CP cross-trait table for the bivariate run.

Tests: `cli.he_cli`, `cli.typed_he.artifacts`, `cli.typed_he.errors`. Oracles: `analysis.he_matrix.*`.

## MLMA (`mlma`)

    gcta mlma model [options]
    gcta mlma loco [options]

Input: exactly one genotype source (`--bfile`, `--mbfile` or a MACH/BEAGLE dosage pair) and required `--out` and `--pheno`. MLMA needs hard calls: a dosage source parses but fails at runtime with the explicit hard-call diagnostic (the reference crashed). The GRM input is optional, at most one of `--grm`/`--mgrm` with `--input-format`: without it the workflow constructs the GRM from the loaded PLINK genotypes, exactly like the legacy runs. Shared slices: the genotype filters (`--keep`/`--remove` are the genotype-side filters), `--mpheno` (default 1), `--qcovar` and `--covar`. The solver slice (`RemlSolverScope::Mlma`) registers the REML solver options `--algorithm`, `--maxit`, `--priors`, `--priors-var`, `--fixed-var`, `--no-constrain`, `--within-family`, `--inversion`, `--diag-adj`, `--diag-mul`, `--force-converge`, `--allow-no-converge` and `--amzvc` with the same ranges and defaults as REML.

| Option | Range / values | Default | Config (`MLMAWorkflow::Options`) |
|---|---|---|---|
| `--subtract-grm <prefix>` | GRM prefix | unset | `subtract_grm_file_`; requires `--grm`, rejects `--mgrm` |
| `--inbred` | flag | off | `inbred_` (inbred diagonal of the constructed GRM); rejected beside `--grm`/`--mgrm` |
| `--no-adjust-covariates` | flag | off | `no_adjust_covariates_` |
| `--device <cpu\|cuda\|metal>` | `cpu`, `cuda`, `metal` | `cpu` | `association_context_.backend` (`cpu` keeps the pinned per-marker `cblas_sgemv`/`cblas_sgemm` path; `cuda`/`metal` run the batched FP32 association scan) |
| `--gpu-id <n>` | integer ≥ 0 | `0` | `association_context_.device_id` (requires `--device cuda` or `--device metal`) |

- `--priors-var` and `--fixed-var` are mutually exclusive. `--subtract-grm` requires `--grm` and rejects `--mgrm` (legacy enforced both rules at runtime); `--input-format` is rejected without a GRM input.
- `--inbred` has no legacy MLMA equivalent: the legacy dispatch always ran the GRM construction for `--make-grm-inbred`, so the option is pinned by a typed-side smoke run rather than a byte comparison.
- `--no-adjust-covariates` replaces `--mlma-no-adj-covar` and `--mlma-no-preadj-covar`, which set the same field; it only takes effect with a covariate input.
- The legacy "disabled in this analysis" warning surface is removed by omission: `--gxe`, `--update-sex`, `--grm-adj`, `--dc`, `--grm-cutoff`, `--reml-est-fix`, `--reml-est-fix-varcov`, `--reml-pred-rand`, `--cvblup`, the likelihood-ratio pair, `--bending`, `--diag-one`, `--prevalence`, `--gxqe` and `--res-diag` are not registered and are usage errors.
- `mlma loco` constructs one leave-one-chromosome-out GRM per chromosome when no GRM input is given; a genotype set with a single chromosome keeps the legacy runtime error with exit 1.
- `--device cuda|metal` is checked when the command starts, before the genotypes are read; an unsupported build, a host without a device or an out-of-range `--gpu-id` exits 1 with the log only. `--device cpu` (the default) keeps the legacy per-marker `cblas_sgemv`/`cblas_sgemm` path byte-identical to the pinned reference.
- Both `mlma model` and `mlma loco` write the Run-contract `Compute device:` line after the device start check succeeds (default `cpu` included).
- Both actions register the shared single-SNP and region filters. The four region windows are usage errors with a dosage source (the dosage loader has no marker table); `--extract-snp`/`--exclude-snp` stay available there.
- Both actions apply the shared dosage rules: `--imput-rsq` and `--update-imput-rsq` are usage errors without a dosage source, and `--chr` and `--autosome` are usage errors with one. A dosage source without those filters still fails at runtime with the hard-call diagnostic.

Artifacts: `<out>.mlma` (`model`) or `<out>.loco.mlma` (`loco`).

Raw mapping: `--mlma` → `mlma model`; `--mlma-loco` → `mlma loco`; `--mlma-subtract-grm` → `--subtract-grm`; `--make-grm-inbred` → `--inbred`; the `--reml-*` solver modifiers take the REML renames; `--extract-snp`, `--exclude-snp`, `--extract-region-snp`, `--exclude-region-snp`, `--extract-region-bp` and `--exclude-region-bp` keep their names.

Tests: `cli.mlma_cli`, `cli.typed_mlma.artifacts`, `cli.typed_mlma.errors`. Oracles: `analysis.mlma_oracle.*`, `analysis.mlma_internal_grm`, `analysis.mlma_matrix.*`, `analysis.mlma_loco_oracle`, `workflow.mlma`, `workflow.mlma_loco`.

## fastGWA (`fastgwa`)

    gcta fastgwa lr [options]
    gcta fastgwa mlm [options]
    gcta fastgwa exact [options]
    gcta fastgwa binary [options]
    gcta fastgwa load-model <model-prefix> [options]

Input: exactly one source (`--bfile`, `--mbfile`, `--bgen`/`--mbgen` with `--sample`, `--pfile`, `--bpfile`, `--mpfile` or `--mbpfile`) and required `--out`. CLI11 fills a typed command mapped onto `FastFAM::Options` and the typed `Pheno`/`Marker`/`Geno`/`Covar` readers; no static v2 registration is used.

| Command | Legacy trigger | Analysis | Sparse GRM |
|---|---|---|---|
| `lr` | `--fastGWA-lr` | ordinary linear regression | forbidden |
| `mlm` | `--fastGWA-mlm` | GRAMMAR-Gamma (GRAM) approximation | required: `--grm-sparse <prefix>` |
| `exact` | `--fastGWA-mlm-exact` | exact V-inverse association test | required |
| `binary` | `--fastGWA-mlm-binary` | GLMM with SPA; normally `--mpheno 2` for the second trait | required |
| `load-model` | `--load-model` | association from a saved model (`.mdl.bin` or `.mdl.bin2`, detected at runtime) | embedded in the model |

Reader options: the shared filters, `--maf` (default 0) and `--max-maf` (default 0.5), `--geno` and `--info` in `[0, 1]` (defaults 1 and 0), and `--dc` in `[-1, 1]` (default −1). `--hard-call-thresh` (default 0.9) and `--dosage-call` are accepted as BGEN compatibility options, but the association loop stays dosage-based.

| Option | Default / range | Commands and interaction |
|---|---|---|
| `--mpheno <n>` | 1-based column, default 1 | fitting commands |
| `--qcovar`, `--covar`, `--rcovar` | covariate files | fitting commands; with `--covar-maxlevel <n>` (default 33) and `--joint-covar` |
| `--save-pheno` | flag | fitting commands; writes `.fastGWA.cphen` with covariates |
| `--test-covar <file>` | diagnostic | `lr`, `mlm`, `exact`, `binary`; keeps its console and log diagnostics and does not change the model |
| `--envir <file>` | file | `lr`, `mlm`: G+GxE two-degree-of-freedom analysis |
| `--grid-size <n>` | integer `>= 2`, default 11 | requires `--envir` |
| `--optimal-rho` | flag | with `--envir`; writes the selected rho |
| `--no-sandwich` | flag (legacy `--noSandwich`) | `lr`, `mlm` with `--envir`; `load-model` |
| `--model-only` | flag | fitting commands; writes a model and skips association |
| `--save-residual` | flag | `mlm`; writes residual and gamma |
| `--c-inf`, `--c-inf-no-filter` | flags | `mlm`, `binary`: tuning confidence output and filter policy |
| `--est-vg <method>` | `REML`, `HE`, `MCREML`; default `REML` | `mlm`, `exact`; MCREML with `--envir` stays a runtime error |
| `--ge <G> <E>` | two finite variance components | `mlm`, `exact`; skips estimation |
| `--force-gwa` | flag | `mlm`, `exact`; retains the MLM after a nonsignificant or negative Vg estimate |
| `--h2-limit <x>` | finite, default 1.6 | `mlm`, `exact`: REML upper limit |
| `--reml-detail` | flag | `mlm`, `exact`, `binary`; writes the REML trace when estimation runs |
| `--rel-only` | flag | `mlm`, `exact`: related-pair HE estimation |
| `--inverse <method>` | `ldlt` (default), `llt`, `cg`, `pardiso`, `tcg`, `lscg`, `inv-t1` | `exact`; only `ldlt` is implemented, the other names keep the runtime unknown-method error |
| `--save-inv` | flag | `exact`; saves the V inverse and skips association |
| `--load-inv <prefix>` | prefix of `.grm.id`/`.grm.inv` | `mlm`, `exact` |
| `--cv-threshold <x>`, `--tao-start <x>` | finite `> 0`, default 0.1; finite `>= 0`, default 0 | `binary` |
| `--burden`, `--set-list <genes>` | flag, gene table | `load-model`: second-step gene burden test |
| `--seed <n>` | nonnegative 32-bit integer, default 0 | 0 derives the seed from the sample IDs |
| `--save-bin` | flag | writes `.snpinfo`/`.bin` output |
| `--nofilter` | flag | writes NA rows instead of removing filtered markers |

- `load-model` rejects the phenotype, covariate, sparse-GRM, analysis-mode, variance and inverse controls the model already embeds; `--model-only` cannot be combined with model loading.
- Explicit `--maf 0` or `--geno 0` has the legacy side effect of enabling `--nofilter`; an unset zero default does not.
- `--envir` is rejected on `exact` and `binary`; the exact-plus-environment combination crashed the reference's association kernel.
- The GLMM burden second step is valid and byte-reproduced. Burden over an LR, MLM or exact model crashes inside the reference, so the typed command reports a clean runtime error instead (K21 in [Known issues](../development/known_issues.md)).
- `--fastGWA` and `--fastGWA-gram` were obsolete errors in the reference and have no typed command. `--no-marker` and `--gwa-no-constrain` were legacy no-ops and are omitted; `--dosage` has no typed replacement and is rejected as an unsupported genotype input (usage error, exit 2). The seven legacy inverse spellings (`--ldlt`, `--llt`, `--cg`, `--pardiso`, `--tcg`, `--lscg`, `--inv-t1`) merge into `--inverse`; `--save-fastGWA-mlm-residual` becomes `--save-residual` and `--noSandwich` becomes `--no-sandwich`.

Artifacts, with `<out>` the `--out` prefix:

| Artifact | Condition |
|---|---|
| `<out>.fastGWA` | every association, including a loaded model; the burden step writes the per-gene table under the same name |
| `<out>.fastGWA.snpinfo`, `<out>.fastGWA.bin` | `--save-bin` |
| `<out>.fastGWA.fastGWA.residual`, `<out>.fastGWA.fastGWA.gamma` | `mlm --save-residual` |
| `<out>.fastGWA.cinf` | `--c-inf` |
| `<out>.fastGWA.reml` | `--reml-detail` when REML runs |
| `<out>.fastGWA.cphen` | `--save-pheno` with covariates |
| `<out>.fastGWA.optimalrho` | `--optimal-rho` with a mixed GxE fit |
| `<out>.fastGWA.mdl.id` with `.fastGWA.mdl.bin` (binary: `.mdl.bin2`) | `--model-only` |
| `<out>.fastGWA.grm.id`, `<out>.fastGWA.grm.inv` | `exact --save-inv` |

Model containers are not byte-compared with the reference: its `MDLHeader` writer leaves padding and some fields uninitialized, so even two legacy writes of one model differ. The typed writer initializes them (K36), so two saves of one LR model are byte-identical. Each model-only scenario checks the magic and `.mdl.id`, then loads the model and compares the resulting `.fastGWA`. MCREML seeds its Monte Carlo vectors from the system clock; on Linux and macOS the artifacts test preloads a test-only clock interposer (`tests/platform/<os>/system_clock_determinism.cpp`).

On x86-64-v3, vectorized fastGWA reductions can change low-order floating-point digits. `cli.typed_fastgwa.artifacts` uses byte identity first, then format-specific numeric comparison for text tables, save-bin records and inverse records at their written or storage precision; identifiers, integer fields, matrix shapes and record counts remain exact. Model containers are checked by magic and `.mdl.id` and loaded for the result comparison rather than byte-compared. The existing `analysis.fastgwa_*`, `model.*` and workflow oracles remain active.

Tests: `cli.fastgwa_cli`, `cli.typed_fastgwa.artifacts`, `cli.typed_fastgwa.errors`. Oracles: `analysis.fastgwa_oracle.*`, `analysis.fastgwa_matrix.*`, `analysis.fastgwa_bgen_info`, `analysis.fastgwa_reml_detail`, `analysis.fastgwa_rare_spa`, `analysis.fastgwa_binary_diagnostics`, `analysis.fastgwa_he_envir`, `analysis.fastgwa_variant_errors`, `analysis.fastgwa_inverse_errors`, `model.envir_sandwich`, `model.envir_nosandwich`, `model.*_roundtrip`, `model.linear_model_errors`, `model.binary_model_errors`, `workflow.fastgwa_*`, `binary.fastgwa_lr`, `binary.fastgwa_glmm`, `format.bgen_compression`, `format.pgen_hardcall`, `format.pgen_dosage`, `format.mpfile`.

## LD (`ld`)

    gcta ld matrix [options]
    gcta ld blocks <snp-list> [options]
    gcta ld prune <rsq> [options]
    gcta ld score [options]
    gcta ld score-multi <set-list> [options]
    gcta ld score-region [size] [options]
    gcta ld max-rsq [options]

`--out` is required. All actions accept the shared filters; `maf_given_` and `max_maf_given_` record whether `--maf`/`--max-maf` were given, because v2 `Geno` treats an explicit `--maf 0` differently from omission. Windows are given in kb and converted to bp exactly once: the runner for the six `LDWorkflow` actions and the `LD` module for `matrix`.

| Action | Sources | Positional | Options (default) | Operation | Artifacts |
|---|---|---|---|---|---|
| `blocks` | `--bfile`, `--mbfile` | `<snp-list>` | `--window-kb` (10000, `[1, 20000]`), `--alpha` (0.05, finite `> 0`), `--include-q` | `Blocks` | `.rsq.ld`, `.r.ld`, `.snp.ld` |
| `prune` | PLINK or a dosage pair | `<rsq>`: finite `[0.0001, 0.9999]` | `--window-kb` (10000), `--device` (`cpu`\|`cuda`\|`metal`, default `cpu`), `--gpu-id` (integer ≥ 0, default `0`, requires `--device cuda` or `--device metal`) | `Prune` | `.prune.in` |
| `score` | PLINK or a dosage pair | none | `--window-kb`, `--rsq-cutoff` (0, `[0, 1]`), `--adjust`, `--dominance`, `--device` (`cpu`\|`cuda`\|`metal`, default `cpu`), `--gpu-id` (integer ≥ 0, default `0`, requires `--device cuda` or `--device metal`) | `MeanRsq` | `.score.ld`, or `.d.score.ld` with `--dominance` |
| `score-multi` | PLINK or a dosage pair | `<set-list>` | `--window-kb`, `--rsq-cutoff`, `--adjust`, `--dominance` | `MultiSet` | `.multi_score.ld`, or `.d.multi_score.ld` |
| `score-region` | `--bfile`, `--mbfile` or `--score-file <file>` | `[size]`: integer `[10, 2147483]` kb, default 200 | `--window-kb`, `--rsq-cutoff`, `--adjust`, `--dominance`, `--score-file` | `Region` | `.score.ld`, or `.d.score.ld` |
| `max-rsq` | PLINK or a dosage pair | none | `--window-kb`, `--rsq-cutoff`, `--adjust`, `--dominance` | `MaxRsq` | `.max_rsq.ld`, or `.d.max_rsq.ld` |
| `matrix` | `--bfile`, `--mbfile` | none | `--window-kb` (integer `[0, 2147483]`, default 1000; 0 is the whole chromosome), `--r`, `--r2`, `--device` (`cpu`\|`cuda`\|`metal`, default `cpu`), `--gpu-id` (integer ≥ 0, default `0`, requires `--device cuda` or `--device metal`) | v2 `LD::process_main` | `<out>.zld` |

- `--alpha` is `alpha_`, `--include-q` is `include_q_`, `--adjust` is `adjust_ld_score_` and `--score-file` is `region_file_`; `step_` and `save_ram_` keep their defaults.
- Dosage sources additionally accept `--imput-rsq`/`--update-imput-rsq`. `--chr`, `--autosome` and `--dominance` with a dosage source are usage errors (legacy rejected the last at runtime).
- The six `LDWorkflow` actions (`blocks`, `prune`, `score`, `score-multi`, `score-region`, `max-rsq`) also register the shared single-SNP and region filters; `matrix` does not. With a dosage source only `--extract-snp`/`--exclude-snp` are valid, and `--score-file` rejects every region filter because no genotypes are read.
- Only `ld prune`, `ld score` and `ld matrix` accept `--device` and write the Run-contract `Compute device:` line; `ld blocks`, `ld score-multi`, `ld score-region` and `ld max-rsq` write none.
- With `--score-file` the workflow reads per-SNP scores instead of genotypes: the sample and marker filters, `--window-kb`, `--rsq-cutoff` and `--adjust` have no work there and are usage errors. `--dominance` stays because it selects the `.d.score.ld` name.
- `matrix` registers the shared v2 `Pheno`/`Marker`/`Geno` modules and calls `LD::process_main(const LD::Options&)` directly. BGEN/PGEN and dosage sources and the six-action options are usage errors there. Preserved quirk: the v2 LD module never reads the r² selector back, so `--r2` output is byte-identical to `--r` output; giving both is a usage error and neither means r.
- `--ld-step` is omitted from typed `ld`: it set a field that no dispatch read (K15); raw `--ld-step` (like raw `--save-ram` beside `--ld`) is accepted and ignored by `RawTranslator` as a compatibility no-op.

Raw mapping: `--ld` → `ld blocks`; `--ld-pruning` → `ld prune`; `--ld-score`, `--ld-score-multi`, `--ld-score-region`, `--ld-max-rsq` and `--ld-matrix` → the same-named actions; `--ld-wind`, `--ld-pruning-wind` and `--make-grm-wt-wind` → `--window-kb`; `--ld-sig` → `--alpha`; `--ld-i` → `--include-q`; `--ld-rsq-cutoff` → `--rsq-cutoff`; `--ld-score-adj` → `--adjust`; `--ld-file` → `--score-file`; the six region and single-SNP filters keep their names.

On x86-64-v3, vectorized accumulation can change the last printed digit of an LD statistic. `cli.typed_ld.artifacts` and `analysis.ld_secondary_blocks` therefore try byte identity first and, only for a mismatching text `.ld` table, compare the complete table with `rel_tol=5e-6` and `abs_tol=1e-6`; binary artifacts and all other differentials stay byte-exact. Production arithmetic and baselines are unchanged, and `analysis.ld_oracle.*` remains the independent numerical oracle.

Tests: `cli.ld_cli`, `cli.typed_ld.artifacts`, `cli.typed_ld.errors`. Oracles: `analysis.ld`, `analysis.ld_oracle.*`, `analysis.ld_secondary_blocks`, `error.ld_file_sparse`, `error.ld_invalid_window`, `error.ld_matrix_errors`.

## Population genetics and PC (`population_pc`)

    gcta paa <ancestral-file> [options]
    gcta ibc [--all] [options]
    gcta fst --subpopulation-file <file> [options]
    gcta pc load <pc-file> [options]
    gcta pc project <project-file> <pc-count> [options]
    gcta gwas-adj-pc <pc-file> <list-file> [options]

Input: exactly one of `--bfile`/`--mbfile` (a MACH/BEAGLE dosage pair is also accepted on `fst`; `paa` and `ibc` stay PLINK-only), the shared filters and `--threads`, and required `--out`. The commands call `PopulationWorkflow`, `PCProjectWorkflow` or `PCAdjustWorkflow` directly.

| Command | Positionals and options | Artifact |
|---|---|---|
| `paa` | `<ancestral-file>`: existing SNP/ancestral-allele file → `ancestral_allele_file_` | `<out>.paa` |
| `ibc` | `--all` (default off) → `include_all_`; replaces the separate `--ibc-all` trigger | `<out>.ibc` |
| `fst` | `--subpopulation-file <file>`, required (alias `--sub-popu`) → `subpopulation_file_`; the legacy empty-file runtime failure becomes a usage error | `<out>.fst` |
| `pc load` | `<pc-file>`: prefix of `.eigenval`/`.eigenvec` → `pc_file_`, `Operation::PcLoading` | `<out>.pcl` |
| `pc project` | `<project-file>`: prefix of a `.pcl` file; `<pc-count>`: integer `[1, 1000]` → `project_file_`, `project_n_` | `<out>.proj.eigenvec`, `<out>.proj.missnp` |
| `gwas-adj-pc` | `<pc-file>`: eigen-file prefix; `<list-file>`: the target summary followed by the PC-loading summaries; `--window-kb` (default 10000) → `window_size_`, with the workflow performing the only kb-to-bp multiplication | `<out>.pcadj.cma`; `.badsnps`, `.freq.badsnps` and `.miss_freq.badsnps` when applicable |

- `frequency_threshold_` is fixed at 0.2 on `gwas-adj-pc`. PC-adjust fixtures must have deterministic IDs; the known NA-dependent missing-ID nondeterminism is neither fixed nor normalized.
- K19 is an explicit deviation: `summary_file::remove_bad_snps` accepted only reference indices above zero, so a reversed first reference marker kept its study alleles, frequency and effect sign. The typed `gwas-adj-pc` accepts index 0 and aligns and flips that marker; the pinned reference shares the defect, so `workflow.pcadjust_reference_index_zero` reverses the first BIM marker and checks the aligned alleles, frequency, effect and the zero LD contribution of its monomorphic reference column without a byte comparison.
- Every genotype-backed action (`paa`, `ibc`, `fst`, `pc load`, `pc project`, `gwas-adj-pc`) registers the shared single-SNP and region filters. `fst` keeps `--extract-snp`/`--exclude-snp` with its dosage source but rejects the four region windows, as do the other dosage-backed commands. `fst` also applies the shared dosage rules: `--imput-rsq` and `--update-imput-rsq` are usage errors without a dosage source, and `--chr` and `--autosome` are usage errors with one.
- Raw mapping: `--paa <file>`, `--ibc`, `--ibc-all`, `--fst`, `--project-loading <prefix> <n>` and `--gwas-adj-pc <list>` map to the commands above; `--gwas-adj-pc-wind <kb>` → `--window-kb`; the six region and single-SNP filters keep their names. The legacy `--pc-loading <prefix>` alone is `pc load`, and beside `--gwas-adj-pc` it becomes the first positional of that command.

Tests: `cli.population_cli`, `cli.typed_population_pc.artifacts`, `cli.typed_population_pc.errors`. Oracles: `workflow.paa_allele_table`, `workflow.fst`, `analysis.fst_three_populations`, `workflow.pca_loading_ref_allele`, `workflow.project_loading_allele_swap`, `error.project_loading_too_many`, `workflow.pcadjust_qc`, `workflow.pcadjust_repeatability`, `workflow.pcadjust_reference_index_zero`.

## fastBAT, mBAT and ACAT (`bat`, `acat`)

    gcta fastbat gene <ma> <gene-list> [options]
    gcta fastbat set <ma> <set-list> [options]
    gcta fastbat segment <ma> [size] [options]
    gcta mbat gene <ma> <gene-list> [options]
    gcta mbat set <ma> <set-list> [options]
    gcta acat --gene-list <file> --snp-list <file> --out <filename> [options]

fastBAT and mBAT: required `--out`, exactly one of `--bfile`/`--mbfile`, and the shared sample, marker, frequency-update and thread options. `<ma>`, `<gene-list>` and `<set-list>` are existing files. The typed runner sets `SBATWorkflow`/`MBATWorkflow` options directly, including the summary-statistics frequency check of `--diff-freq`, and never passes through COJO fields.

| Option | Range / values | Default | Actions |
|---|---|---|---|
| `--window-kb` | `[0, 1000]`, multiplied by 1000 exactly once | 50 | gene actions |
| `[size]` | segment size, integer `[10, 10000]` kb | 100 | `fastbat segment` |
| `--ld-cutoff` | the legacy r² value, finite and `> 0.01`; the runner applies `sqrt` before setting `ld_cutoff_` | 0.9 | all five |
| `--genomic-control` | `auto` or a finite value in `[1, 10]` | unset | all five |
| `--write-snpset` | flag | off | all five |
| `--svd-gamma` | finite, `(0.8, 1)` | 0.9 | mBAT |
| `--print-all-p` | flag | off | mBAT |
| `--diff-freq <x>` | finite `[0, 1]` | `0.2` | all five; `frequency_threshold_` |

| Action | Artifact | With `--write-snpset` |
|---|---|---|
| `fastbat gene` | `<out>.gene.fastbat` | `<out>.gene.snpset` |
| `fastbat set` | `<out>.fastbat` | `<out>.snpset` |
| `fastbat segment` | `<out>.seg.fastbat` | `<out>.seg.snpset` |
| `mbat gene` | `<out>.gene.assoc.mbat` | `<out>.gene.snpset.mbat` |
| `mbat set` | `<out>.set.assoc.mbat` | `<out>.set.snpset.mbat` |

The five fastbat/mbat actions register the shared single-SNP and region filters of the shared loader (PLINK input only); the reference applied them to every fastBAT/mBAT mode and the typed runs stay byte-identical. `acat` takes none of them.

An option that does not belong to an action is a usage error, for example `--window-kb` on a set or segment action. `--diff-freq` is the documented legacy threshold of the summary-versus-reference allele-frequency check: a SNP is kept only when its summary frequency differs from the reference sample by strictly less than the threshold; one at or above it is dropped and listed in the seven-column `<out>.freq.badsnps` table. `--diff-freq 1` therefore does not switch the check off: it still drops a SNP whose frequencies are 0 and 1, and `--diff-freq 0` drops every SNP. If every SNP is dropped, the table is written and the run fails with `none of the SNPs in the GWAS summary data can be found in the genotype data.` The pinned reference rejects the flag and keeps its threshold at 0.2, so the default run stays byte-identical to it and the other values are pinned by typed-only behavioral assertions (`cli.typed_bat.artifacts`, the `diff_freq_*` runs). ACAT reads summary p-values only and rejects the option.

ACAT requires existing gene and SNP list files. The SNP list carries a header line and is read by column: 1 the chromosome, 3 the SNP position, 6 the sample size, 7 the allele frequency (`AF1`) and 13 the p-value. The gene list has no header and holds the chromosome, gene start, gene end and gene name in columns 1 to 4. `--max-maf` is finite in `(0, 0.5]`, default 0.01; `--min-mac` is a nonnegative integer, default 20; `--window-bp` (alias `--wind`) is a nonnegative integer bp extension, default 0. Unlike every genotype-based command, `--out` (alias `--out-file`) is the complete output filename, not a prefix: ACAT creates no `<out>.log`, offers no `--threads` and no genotype filters, and calls `acat_func` directly.

Raw mapping: `--fastBAT` plus `--fastBAT-gene-list`, `--fastBAT-set-list` or `--fastBAT-seg` → the fastBAT actions; `--mBAT-combo` plus `--mBAT-gene-list`/`--mBAT-set-list` → the mBAT actions (separate actions replace the legacy gene-before-set-before-segment precedence); `--fastBAT-wind`/`--mBAT-wind` → `--window-kb`; `--fastBAT-ld-cutoff` (used by both raw fastBAT and raw mBAT; `--mBAT-ld-cutoff` is not in `known_raw_flags()` and is rejected as an unknown raw option) and the shared `--cojo-gc` → `--ld-cutoff` and `--genomic-control`; `--diff-freq` and the six region and single-SNP filters keep their names; `--fastBAT-write-snpset`/`--mBAT-write-snpset` → `--write-snpset`; `--mBAT-svd-gamma` and `--mBAT-print-all-p` → the kebab-case names; `--acat` → `acat`, with `--gene-list`, `--snp-list`, `--min-mac` and `--wind` keeping their names.

On x86-64-v3, a fastBAT segment p-value can move in its last printed digit because the vector reduction order changes. `cli.typed_bat.artifacts` tries byte identity first and uses `assert_tables_close` with `abs_tol=1e-12` only for a mismatching `.seg.fastbat` table; other artifacts and the existing mBAT comparison semantics are unchanged.

Tests: `cli.bat_cli`, `cli.typed_bat.artifacts`, `cli.typed_bat.errors`. Oracles: `workflow.fastbat`, `workflow.mbat`, `analysis.acat`, `error.acat_missing_input`.

## GSMR and mtCOJO (`mr`)

    gcta gsmr <exposure-list> <outcome-list> [options]
    gcta mtcojo <trait-list> [options]

Input: exactly one of `--bfile`/`--mbfile` (the PLINK fileset is the LD reference panel, read through the shared v2 loader; BGEN and PLINK2 panels are usage errors) and required `--out`. `--update-sex` is not registered because the analyses never read sex. Every list line is `<trait-name> <summary-file> [population-prevalence [sample-prevalence]]`; the first line of the mtCOJO list is the target trait. The parser fills the analysis-layer `MROptions` directly and the runner calls `run_gsmr_analysis`/`run_mtcojo_analysis`.

| Option | Range / values | Default | Config (`MROptions`) | Command |
|---|---|---|---|---|
| `--ref-ld-chr <dir>`, `--w-ld-chr <dir>` | existing LD score and weight directories | unset | `ref_ld_dir_`, `w_ld_dir_` | required pair on `mtcojo`; on `gsmr` only with `--sample-overlap 0` |
| `--diff-freq <x>` | finite `[0, 1]` | 0.2 | `freq_thresh_` | both |
| `--gwas-thresh <x>` | finite `[0, 1]` | `5e-8` | `gwas_thresh_` | both |
| `--heidi-thresh <std> [global]` | one or two finite reals in `[0, 1]` | `0.01 0.01` | `std_heidi_thresh_`, `global_heidi_thresh_` | both |
| `--gsmr-ld-fdr <x>` | finite `[0, 1]` | 0.05 | `ld_fdr_thresh_` | both |
| `--clump-kb <x>` | finite `[0, 1e6]` | 10000 | `clump_wind_size_` | both |
| `--clump-r2 <x>` | finite `[0, 1]` | 0.05 | `clump_r2_thresh_` | both |
| `--snp-min <n>` | integer `[0, 1000000]` | 10 | `nsnp_gsmr_` | both |
| `--gsmr2-beta` | flag | off | `gsmr_beta_version_ = 1` | both |
| `--direction <n>` | `0` forward, `1` reverse, `2` bidirectional | 0 | `gsmr_direction_` | gsmr |
| `--sample-overlap <n>` | `0` LD score regression, `1` correlation of SNP effects | unset (−9): no sample overlap | `gsmr_so_alg_` | gsmr |
| `--effect-plot` | flag | off | `effect_plot_` | gsmr |
| `--bxy-file <file>` | existing file | unset | `mtcojo_bxy_file_` | mtcojo |

`--diff-freq` is the threshold of the other frequency check, `summary_file::remove_freq_diff_snps`, which `gwas-adj-pc` runs as well with the fixed 0.2: it collects every available frequency for a SNP — the reference sample frequency when the SNP is in the reference, plus each study frequency that is flagged and non-NaN — and drops the SNP when the largest pairwise difference among them exceeds `x` (strictly), study-versus-study pairs included. The dropped names are written one per line to `<out>.freq.badsnps`, the run fails when more than 5% of the SNPs are dropped, and `1` disables the check because no frequency difference can exceed it.

- `gsmr`: `--sample-overlap 0` requires the LD score pair and the pair requires `--sample-overlap 0`; `--sample-overlap 1` rejects the pair. Legacy read the pair only for the LD score regression and ignored it otherwise.
- `mtcojo` requires `--ref-ld-chr` and `--w-ld-chr` at parse time (every legacy run without them failed at runtime). `--direction`, `--sample-overlap` and `--effect-plot` were parsed there but never read and are rejected.
- `--heidi-thresh 0` alone disables both HEIDI thresholds; `--heidi-thresh 0 <global>` keeps the explicit global value. `--snp-min` renames `--gsmr-snp-min` and absorbs the `--gsmr-snp` alias.
- Nonexistent list, bxy and LD directory paths fail the `ExistingFile`/`ExistingDirectory` validators before the log opens; wrong but parseable file contents keep the runtime failure with the legacy diagnostic.
- `--gsmr-ld-fdr` and `--gsmr2-beta` keep their published GSMR2 names. `--gsmr-alg`, `--heidi-snp` and `--clump-p1` were obsolete errors and are not carried.
- mtCOJO falls back to the rg-based `bxy` when GSMR finds fewer instruments than `--snp-min`; the estimate is logged as `bxy <value> NA` and drives the conditional columns (K30). The pinned reference overwrote it with NaN, so `workflow.mtcojo_beta_shortfall` is pinned by the conditional formula, not by a reference comparison.

Artifacts: `gsmr` writes `<out>.gsmr` every run, `<out>.eff_plot.gz` with `--effect-plot` and enough instruments, and `<out>.pleio_snps` when HEIDI outliers were filtered. `mtcojo` writes `<out>.mtcojo.cma` every run and `<out>.pleio_snps` when outliers were filtered during the bxy estimation. Both write the QC side effects `<out>.badsnps`, `<out>.freq.badsnps` and `<out>.mono.badsnps` when the corresponding filter removes SNPs.

Raw mapping: `--gsmr-file <exposure> <outcome>` → `gsmr <exposure-list> <outcome-list>`; `--mtcojo-file <traits>` → `mtcojo <trait-list>`; `--gsmr-direction` → `--direction`; `--gsmr-so` → `--sample-overlap`; `--mtcojo-bxy` → `--bxy-file`; the threshold options and `--effect-plot` keep their names.

Tests: `cli.mr_cli`, `cli.typed_mr.artifacts`, `cli.typed_mr.errors`. Oracles: `workflow.gsmr*`, `workflow.mtcojo*`, `error.gsmr_option_matrix`, `error.mtcojo_ld_errors`.

## Expression: ERM and eCOJO (`erm`, `ecojo`)

    gcta erm --efile <expression-file> [options]
    gcta ecojo select <summary-file> [options]
    gcta ecojo blup <summary-file> <lambda> [options]

Both commands require `--out` and accept `--threads`. The parser fills local `ErmOptions`/`EcojoOptions` and the runner calls `run_erm_analysis`/`run_ecojo_analysis`.

| Command | Input | Options | Artifact |
|---|---|---|---|
| `erm` | `--efile <expression-file>` (required) | `--algorithm`: `1` standardized probes (default), `2` centered probes, `3` individual-centered; `--output-format`: `binary` (default) or `gz` | `<out>.E.grm.bin`, `.E.grm.N.bin`, `.E.grm.id`, or `<out>.E.grm.gz` and `.E.grm.id` |
| `ecojo select` | `--efile` required: a correlation-only selection is rejected rather than reproducing the old path's accidental BLUP fallback | `--p-cutoff`: finite `(0, 0.05]`, default `5e-6`; `--collinearity`: finite `[0.01, 1.0]`, default 0.9 | `<out>.slct.ecojo` (at least one selected signal) |
| `ecojo blup` | exactly one of `--efile` or `--e-cor <file>` (a precomputed correlation matrix); both is a usage error instead of silently preferring `--efile` | `<lambda>`: finite `[0.01, 0.99]` | `<out>.blup.ecojo` |

- The selection-only `--p-cutoff` and `--collinearity` are rejected on `blup` instead of becoming unread no-ops. The eCOJO collinearity upper bound is 1.0, which the legacy runtime accepted despite its diagnostic saying 0.99.
- Raw mapping: `--make-erm` → `erm`; `--make-erm-alg` → `--algorithm`; `--make-erm-gz` → `--output-format gz`; `--efile` and `--e-cor` keep their names; `--ecojo-slct` → `ecojo select`; `--ecojo-blup` → `ecojo blup`; the `--ecojo <summary>` value becomes the positional; `--ecojo-p` → `--p-cutoff`; `--ecojo-collinear` → `--collinearity`.

Tests: `cli.eqtl_cli`, `cli.typed_eqtl.artifacts`, `cli.typed_eqtl.errors`. Oracles: `workflow.erm_*`, `workflow.ecojo_*`, `error.erm_invalid_algorithm`, `error.erm_gz_io`, `error.ecojo_too_many`, `error.ecojo_output_errors`.

## Simulation (`simulation`)

    gcta simu qt [options]
    gcta simu cc <cases> <controls> [options]

Input: exactly one of `--bfile`, `--mbfile` or a MACH/BEAGLE dosage pair (the shared `GenotypeData` loader; BGEN/PGEN is not part of this family), the shared filters, and required `--out` and `--causal <file>`. The runner invokes `GWASSimulationWorkflow` directly.

| Option | Range / values | Default | Config (`GWASSimulationWorkflow::Options`) |
|---|---|---|---|
| `<cases>`, `<controls>` | integers `>= 10` | required on `cc`; stay 0 on `qt` | `case_count_`, `control_count_` |
| `--rep` | integer `[1, 10000]` | 1 | `replicates_` |
| `--hsq` | finite `[0, 1]` | 0.1 | `heritability_` |
| `--prevalence` | finite `[0.0001, 0.5]`; `cc` only | 0.1 | `prevalence_` |
| `--causal` | existing QTL/causal-locus file | required | `qtl_file_` |
| `--seed` | finite real `> 100`, at most `INT_MAX` | random negative seed derived from the clock | `seed_`, truncated to an integer when explicitly given |
| `--effect-model` | `0` \| `1` | 0 | `effect_model_` |
| `--em-bayes-b` | flag | off | `em_bayes_b_` |
| `--output-causal` | flag; requires `--em-bayes-b` | off | `output_causal_` |

- An explicit seed drives both the unspecified QTL effects and the phenotype generation (the K12 fix); a fractional value is truncated after validation, like the legacy real-to-integer assignment. `--output-causal` without emBayesB was ineffective in legacy and is a usage error now.
- Both actions register the shared single-SNP and region filters. The four region windows are usage errors with a dosage source; `--extract-snp`/`--exclude-snp` stay available there.

Artifacts: `<out>.phen` and `<out>.par`; emBayesB runs write `<out>.emb` and `<out>.par` and no `.phen`. For the same explicit seed and thread count, typed and reference runs match `.phen` and `.par` byte for byte. The pinned-reference manifest compares only `.par` for its three simulation scenarios because the reference ignores the seed; the typed differentials do not use that exception.

Raw mapping: `--simu-qt` → `simu qt`; `--simu-cc <cases> <controls>` → `simu cc <cases> <controls>`; `--simu-rep`, `--simu-hsq`, `--simu-k`, `--simu-causal-loci`, `--simu-seed`, `--simu-eff-mod` and `--simu-embayesb` → `--rep`, `--hsq`, `--prevalence`, `--causal`, `--seed`, `--effect-model` and `--em-bayes-b`; `--simu-ouput-causal` → `--output-causal` (the legacy misspelling is not carried); the six region and single-SNP filters keep their names.

Tests: `cli.simulation_cli`, `cli.typed_simu.artifacts`, `cli.typed_simu.errors`. Oracles: `workflow.simu_qt`, `workflow.simu_cc`, `workflow.simu_emb`, `error.simu_seed`.

## SNP BLUP (`blup_snp`)

    gcta blup-snp <indi-blup-file> --out <prefix>
        (--bfile <prefix> | --mbfile <list> | --dosage-mach <dose> <info>
        | --dosage-mach-gz <dose> <info> | --dosage-beagle <dose> <info>) [options]

An independent bypass, not a REML slice: the command consumes individual BLUP files written by any run (the REML `.indi.blp` files or user-supplied ones). The positional must exist (`indi_blup_file_`); the input is exactly one PLINK or dosage source. The shared filters apply, with `--autosome-num` in `[1, 100]` (default 22), `--maf` in `[0, 0.5]` (default 0), `--max-maf` in `(0, 0.5]` (default 0, off) and `--imput-rsq` in `[0, 1]` (default 0, dosage only).

- The runner uses the shared PLINK or two-file MACH, gzip MACH or BEAGLE loader, loads the BLUP file through `GenotypeData::read_indi_blup` in the legacy order and calls `SNPBLUPWorkflow` with `Operation::HardCalls` for PLINK input or `Operation::Dosage` for a dosage source. It runs no fitting and no format conversion.
- The shared single-SNP and region filters are registered; the four region windows are usage errors with a dosage source, while `--extract-snp`/`--exclude-snp` stay available.
- `--chr`/`--autosome` with a dosage input and `--imput-rsq`/`--update-imput-rsq` without one are usage errors. `--update-sex` stays available on both input kinds.
- Raw mapping: `--blup-snp <indi-blup-file>` → `blup-snp <indi-blup-file>`; `--extract-snp`, `--exclude-snp`, `--extract-region-snp`, `--exclude-region-snp`, `--extract-region-bp` and `--exclude-region-bp` keep their names; REML and HE flags are unknown options on the command.

Artifact: `<out>.snp.blp`, byte-identical to the reference at the same thread count. The log reaches the SNPBLUP workflow messages and carries no legacy `Accepted options:` echo.

Tests: `cli.blup_snp_cli`, `cli.typed_blup_snp.artifacts`, `cli.typed_blup_snp.errors`. Oracles: `analysis.snp_blup`, `cli.typed_entry.contract`.

## HapMap genetic distance (`hapmap_distance`)

    gcta hapmap-distance <map-prefix> --bfile <prefix> --out <prefix> [options]

An independent bypass, not a `simu` action and not a genotype workflow: the runner calls `genetic_distance::read_plink_bim(<bfile>.bim)` and then `genetic_distance::write_hap_map(...)` with the same algorithm and file naming as the legacy early return. It does not construct `GenotypeData`, read FAM/BED data or apply genotype filters.

| Argument | Range | Default | Config |
|---|---|---|---|
| `<map-prefix>` | positional HapMap filename prefix | required | `map_prefix_` |
| `--bfile` | PLINK binary prefix; only `.bim` is read | required | `input_.bfile_` |
| `--out` | output prefix | required | `runtime_.out_` |
| `--autosome-num` | integer `[1, 100]` | 22 | `input_.autosome_num_` |
| `--threads` | integer `[1, 1000]` | `OMP_NUM_THREADS`, otherwise 1 | `runtime_.threads_` |

`--mbfile`, dosage inputs, genotype filters and the legacy `--hapmap-genet-dst` spelling are not accepted. The `.bim` chromosomes must be numeric and at most `--autosome-num` (the map prefix holds one file per autosome); another label or chromosome fails at runtime with exit 1 (K28, K33). Artifact: `<out>.genetdst`, byte-identical to the retired `--hapmap-genet-dst` invocation on the reference at the same thread count.

Tests: `cli.hapmap_distance_cli`, `cli.typed_hapmap_distance.artifacts`, `cli.typed_hapmap_distance.errors`. Oracle: `workflow.hapmap_distance_edges`.
