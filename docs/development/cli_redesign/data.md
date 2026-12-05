# Data — new CLI specification

> **Status: migration.** These commands are available only as `gcta64 next data
> ...`. They use CLI11 typed commands and call the `Geno` module, the shared
> `GenotypeData` loaders and writers or `raw_illumina::convert` directly. Raw
> flags, legacy subcommands and v2 dispatch are unchanged. No legacy argv
> translation is involved.

## Command syntax

    gcta64 next data make-bed [options]
    gcta64 next data freq [options]
    gcta64 next data freq-v1 [options]
    gcta64 next data freq-x [options]
    gcta64 next data recode [options]
    gcta64 next data recode-transposed [options]
    gcta64 next data sum-geno-x [options]
    gcta64 next data raw-illumina <file-list> <summary> [options]

Exactly one action is required; the legacy trigger precedence that made raw
combinations order-dependent cannot be expressed. `--out` is required. Help
exits 0; help and usage errors return before a log is opened or data are read,
and usage errors exit 2. Runtime analysis errors keep the workflow diagnostics
and exit 1. Every explicit real value and every member of a list option
rejects NaN and Inf, including values that CLI11 range validators cannot
reject by themselves. All spelling is lower-kebab-case.

## Shared input and filtering

Every genotype-backed action (all actions except `raw-illumina`, which takes
its two positional files instead and is the only exception to the source rule)
requires exactly one genotype source:

- `freq`, `freq-x`, `recode-transposed` and `sum-geno-x`: exactly one of
  `--bfile` or `--mbfile`; dosage sources are rejected.
- `make-bed`, `freq-v1` and `recode`: exactly one of `--bfile`, `--mbfile`,
  `--dosage-mach <dose> <info>`, `--dosage-mach-gz <dose> <info>` or
  `--dosage-beagle <dose> <info>`.

All genotype-backed actions accept `--keep`, `--remove`, `--extract`,
`--exclude`, `--chr`, `--autosome`, `--autosome-num`, `--maf`,
`--max-maf`, `--update-ref-allele`, `--update-freq`, `--update-sex` and
`--threads` (integer `[1,1000]`; 0 keeps `OMP_NUM_THREADS`). Their filtering
order is the existing `GenotypeData` loader order. `--maf` is finite in
`[0, 0.5]`; `--max-maf` is finite in `(0, 0.5]`; `--autosome-num` is in
`[1,100]` (default 22). `--chr` is in `[1,100]` and its upper end must also be
at most `autosome-num + 4`: raw `main()` performs this `Marker` registration
check before choosing v2 or legacy dispatch. The v2-backed actions accept one
or two values (an inclusive chromosome range), the legacy-backed actions one.

Dosage sources additionally accept `--imput-rsq` (finite, `[0,1]`) and
`--update-imput-rsq`; either option with PLINK input is a usage error. The
dosage loaders have no chromosome or region handling, so `--chr`,
`--autosome` and the four region windows are usage errors with a dosage
source instead of silently ignored options; the single-SNP spellings
`--extract-snp` and `--exclude-snp` stay available.

## v2 metadata and phenotype options

The five v2-backed actions (`make-bed`, `freq`, `freq-x`,
`recode-transposed`, `sum-geno-x`) additionally accept:

- `--bim <file>` and `--fam <file>`: override the `.bim`/`.fam` component of a
  single `--bfile`. With `--mbfile` they are usage errors, because the
  multi-file registration would overwrite the override.
- `--pheno <file>`: read phenotypes from a phenotype file and drop samples
  with missing phenotype values.
- `--mpheno <column>`: 1-based phenotype column, default 1; requires
  `--pheno`.

`make-bed` rejects all four once a dosage source or a legacy single-SNP or
region filter forces the legacy backend. The legacy-backed `freq-v1` and
`recode` do not offer them at all.

## Legacy single-SNP and region filters

`make-bed`, `freq-v1` and `recode` accept the legacy marker selections
`--extract-snp <snp>`, `--exclude-snp <snp>`,
`--extract-region-snp <snp> <kb>`, `--exclude-region-snp <snp> <kb>`,
`--extract-region-bp <chr> <bp> <kb>` and `--exclude-region-bp <chr> <bp>
<kb>`. Region windows are integers in `[1,100000]` kb and region chromosomes
in `[1,100]`. A single-SNP spelling and its `*-region-snp` alternative are
mutually exclusive. The legacy layer keeps one shared region-window field
(`extract_region_wind_`), so every region window given on a command must use
the same kb value; differing windows are a usage error instead of a silent
last-wins override. On `make-bed`, a two-value `--chr` range combined with any
single-SNP or region filter is a usage error.

## Actions and typed mapping

| Action | Backend | Action-specific options | Defaults and validation | Workflow operation |
|---|---|---|---|---|
| `make-bed` | v2 `Geno` for pure PLINK input; shared `GenotypeData` with a dosage source or a legacy single/region filter | metadata slice, legacy marker filters | `--geno` is not offered | `Geno::DataOperation::MakeBed` or `GenotypeData::save_plink` |
| `freq` | v2 `Geno`, PLINK only | `--geno`, metadata slice | `--geno` finite `[0,1]`, default 1 | `Geno::DataOperation::Frequency` |
| `freq-v1` | shared `GenotypeData`, all sources | legacy marker filters | none | `GenotypeData::save_freq(false)` |
| `freq-x` | v2 `Geno`, PLINK only | `--geno`, metadata slice | `--geno` finite `[0,1]`, default 1 | `FrequencyX`: X chromosome pinned (`autosome-num+1`), unknown-sex samples excluded |
| `recode` | shared `GenotypeData`, all sources | `--method`, legacy marker filters | `--method raw\|nomiss\|std`, default `raw`; `std` with dosage is a usage error | `GenotypeData::save_x_mat(nomiss, std)` |
| `recode-transposed` | v2 `Geno`, PLINK only | `--method`, `--geno`, metadata slice | `--method` default `nomiss`; `--geno` finite `[0,1]`, default 1 | `RecodeRaw`/`RecodeNomiss`/`RecodeStd` |
| `sum-geno-x` | v2 `Geno`, PLINK only | metadata slice | `--geno` is not offered | `SumGenoX`: X chromosome pinned, genotypes summed by sex |
| `raw-illumina` | `raw_illumina::convert` | `--gencall` | finite `[0,1]`, default 0.7 | raw report conversion |

## Legacy spellings and dead flags

| Legacy | New CLI |
|---|---|
| `--make-bed` | `data make-bed` |
| `--freq` | `data freq` (v2 `.frq` product); runs that need the legacy `.freq` artifact, and every dosage run, are carried by `freq-v1` |
| `--freq-v1` | `data freq-v1` (legacy `.freq` writer; not an alias of `freq`) |
| `--freqx` | `data freq-x` |
| `--sum-geno-x` | `data sum-geno-x` |
| `--recode` | `data recode` with `--method raw` (the default) |
| `--recode-nomiss` | `data recode --method nomiss` |
| `--recode-std` | `data recode --method std` |
| `--recodet [method]` | `data recode-transposed [--method]` (default `nomiss`) |
| `--raw-files <list>` | `data raw-illumina <file-list> <summary>` (first positional) |
| `--raw-summary <file>` | `data raw-illumina <file-list> <summary>` (second positional; required) |
| `--gencall` | `--gencall` on `raw-illumina` |
| `--bfile2` | omitted |
| `--ssq` | omitted |
| `--dosage` | omitted; dosage input is spelled `--dosage-mach`, `--dosage-mach-gz` or `--dosage-beagle` |

The data family also claims the v2-parser spellings `--bim` and `--fam`
(their five v2-backed actions are the mapping above) and records `--bed` as
unsupported, because the v2 parser lists it without providing a BED loader:
the raw path fails with its explicit "no genotype file is specified"
diagnostic, so there is no capability to carry.

The omitted spellings are dead flags, not hidden capabilities: `--bfile2`
only writes its value into `LegacyDataOptions` (src/cli/LegacyDataOptions.cpp:31-35)
and no loader reads it — it is not a two-dataset merge; `--ssq` feeds
`calcu_mu(bool ssq_flag)`, whose parameter is never read
(src/data/individual/GenotypeData.cpp:986-997), so it has no scientific
effect and `freq-v1` always writes the plain `.freq`; `--dosage` is an opaque
parser entry (src/cli/LegacyOptionSpec.cpp:562) without a module consumer.
Legacy trigger spellings on a `next data` command are unknown options and
usage errors. The products of `freq` and `freq-v1` differ by design
(`.frq` versus `.freq`); neither fakes the other.

## Artifacts and differential coverage

The new and current legacy implementations must write byte-identical primary
artifacts at the same thread count. Representative cases run at 1 and 4
threads; no numerical normalization or baseline rewrite is permitted.

| Action | Primary artifacts |
|---|---|
| `make-bed` | `.bed`, `.bim`, `.fam` |
| `freq` | `.frq` |
| `freq-v1` | `.freq` |
| `freq-x` | `.frq` (X chromosome, sex-filtered) |
| `recode` | `.xmat.gz` |
| `recode-transposed` | `.xmat` |
| `sum-geno-x` | `.sum` |
| `raw-illumina` | `.map`, `.ped` |

Implementation tests are `cli.data_cli`, `cli.next_data.artifacts` and
`cli.next_data.errors`. Existing oracle tests remain unchanged, including all
failure scenarios. The machine-readable companion is the `data` family in
`tests/cli_capability_ledger.json`, checked by `cli.capability_ledger.audit`.

## Deferred capabilities

Not part of this slice and not claimed by the `data` family: BGEN and PGEN
inputs (they keep their own slice); `--no-marker` (FastFAM
accepts it without a consumer, src/analysis/fastgwa/FastFAM.cpp:3063-3066);
`--save-pheno` (fastGWA owner, src/analysis/fastgwa/FastFAM.cpp:3154-3157,
pinned by `workflow.fastgwa_save_pheno`); `--nofilter` (fastGWA spelling with
no data-loader consumer); `--dosage-call`, `--hard-call-thresh` and `--info`
(BGEN/PGEN input options); `--dc` (owned by the GRM-input family). The
`--save-ram` spelling was deferred here before its role was understood: the
dense GRM pruning path behind `--save-ram` belongs to the GRM-input family
(`grm prune-big-k --threshold`), not to LD, whose mapping keeps its workflow
default and does not expose the flag.
