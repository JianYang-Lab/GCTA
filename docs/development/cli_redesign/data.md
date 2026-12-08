# Data — new CLI specification

> **Status: implemented.** These commands are the top-level `gcta64 data
> ...` entry and the only way to drive the data actions: the raw --flag
> interface and the legacy subcommand spellings have been removed from the
> binary. They use CLI11 typed commands and call the `Geno` module, the shared
> `GenotypeData` loaders and writers or `raw_illumina::convert` directly. No
> legacy argv translation is involved. The pinned legacy reference binary
> (build-time `GCTA_LEGACY_REFERENCE`) keeps the retired raw spellings and is
> used only as the historical oracle of the typed differential tests.

## Command syntax

    gcta64 data make-bed [options]
    gcta64 data freq [options]
    gcta64 data freq-v1 [options]
    gcta64 data freq-x [options]
    gcta64 data recode [options]
    gcta64 data recode-transposed [options]
    gcta64 data sum-geno-x [options]
    gcta64 data raw-illumina <file-list> <summary> [options]
    gcta64 data test-covar <template> [options]

Exactly one action is required; the legacy trigger precedence that made raw
combinations order-dependent cannot be expressed. `--out` is required. Help
exits 0; help and usage errors return before a log is opened or data are read,
and usage errors exit 2. Runtime analysis errors keep the workflow diagnostics
and exit 1. Every explicit real value and every member of a list option
rejects NaN and Inf, including values that CLI11 range validators cannot
reject by themselves. All spelling is lower-kebab-case.

## Shared input and filtering

Every genotype-backed action requires exactly one genotype source:

- `freq`, `freq-x` and `recode-transposed`: exactly one of `--bfile`,
  `--mbfile`, `--bgen <file>`, `--mbgen <list>`, `--pfile <prefix>`,
  `--bpfile <prefix>`, `--mpfile <list>` or `--mbpfile <list>`. The
  MACH/BEAGLE dosage-file sources are rejected.
- `sum-geno-x`: exactly one of `--bfile` or `--mbfile` (BGEN/PGEN rejected).
- `make-bed`: exactly one of `--bfile`, `--mbfile`, `--bgen <file>`,
  `--dosage-mach <dose> <info>`, `--dosage-mach-gz <dose> <info>` or
  `--dosage-beagle <dose> <info>`. `--mbgen`, `--pfile` and `--mbpfile` are
  usage errors on `make-bed` (see above).
- `freq-v1` and `recode`: exactly one of `--bfile`, `--mbfile`,
  `--dosage-mach <dose> <info>`, `--dosage-mach-gz <dose> <info>` or
  `--dosage-beagle <dose> <info>`; BGEN/PGEN sources are usage errors.

BGEN and PGEN sources select the v2 streaming readers on every action that
accepts them. A BGEN source (`--bgen`) requires `--sample <file>`; PGEN
sample sex comes from the `.psam`. Two boundaries are deliberate rejections
rather than capabilities: `make-bed` accepts a single-file `--bgen` only
(the pinned reference's `--mbgen` make-bed output is corrupt, and the raw
PGEN make-bed runs produced no valid artifacts, so `--mbgen`, `--pfile`,
`--bpfile`, `--mpfile` and `--mbpfile` are usage errors there), and `sum-geno-x` stays PLINK-only
(`--bfile`/`--mbfile`) because the reference's BGEN/PGEN sum-geno-x products
are wrong; both rejections are pinned in `cli.typed_data.artifacts` and
`cli.typed_data.errors`.

All genotype-backed actions accept `--keep`, `--remove`, `--extract`,
`--exclude`, `--chr`, `--autosome`, `--autosome-num`, `--maf`,
`--max-maf`, `--update-ref-allele`, `--update-freq`, `--update-sex` and
`--threads` (integer `[1,1000]`; 0 keeps `OMP_NUM_THREADS`). Their filtering
order is the existing `GenotypeData` loader order. `--maf` is finite in
`[0, 0.5]`; `--max-maf` is finite in `(0, 0.5]`; `--maf` cannot exceed
`--max-maf`; `--autosome-num` is in `[1,100]` (default 22). `--chr` is in `[1,100]` and its upper end must also be
at most `autosome-num + 4`: the typed parser performs the same `Marker`
registration check before dispatch. `make-bed`, `freq`, `freq-x` and
`recode-transposed` accept one or two values (an inclusive chromosome range);
the other actions accept one.

Dosage sources additionally accept `--imput-rsq` (finite, `[0,1]`) and
`--update-imput-rsq`; either option with PLINK input is a usage error. The
dosage loaders have no chromosome or region handling, so `--chr`,
`--autosome` and the four region windows are usage errors with a dosage
source instead of silently ignored options; the single-SNP spellings
`--extract-snp` and `--exclude-snp` stay available.

## BGEN decoding and quality slice

The BGEN-backed actions accept the decoding controls of the retired raw v2
path: `--dosage-call` turns the per-SNP dosage into hard calls (with `d` the
probability dosage in `[0,2]`, the call is 2 when `d > 1.5`, 0 when
`d < 0.5`, otherwise 1), and `--hard-call-thresh <t>` (finite `[0,1]`,
default 0.9) makes the probability-threshold hard calls it always made.
`--info <bound>` (finite `[0,1]`) is a per-marker quality filter on the BGEN
stream; `--geno <rate>` (finite `[0,1]`) is the equivalent filter on `freq`,
`freq-x` and `recode-transposed`. `--max-maf`/`--maf` keep their shared-loader
semantics. `make-bed` also routes a BGEN source through the v2 streaming
writer, so BGEN input converts to PLINK with the same artifacts as a
`--bfile` run.

## Standalone covariate diagnostic

    gcta64 data test-covar <template> [options]

`test-covar` carries the standalone `--test-covar` diagnostic: it reads the
template file (the sample-ID template that fixes the design rows) and the
covariate slices `--qcovar`, `--covar`, `--rcovar`, `--envir` and
`--covar-maxlevel`, prints the raw and mapped design matrices to the console
and writes nothing but the log. `--out` is required and runtime failures
(the loader diagnostics, "no covariate data is available for --test-covar."
without any covariate slice) keep exit 1 with a log. It takes no genotype or
phenotype input and no association is run; the joint
`fastgwa lr --test-covar` association diagnostics stay on the fastGWA
command and are pinned by `cli.typed_fastgwa.artifacts`. The matrix and
failure diagnostics are pinned by the `covar.*` design-matrix scenarios
(`tests/regression/test_covar.py`) and `pheno.matrix.*`.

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

`make-bed` rejects all four once a dosage source, a BGEN source or a legacy
single-SNP or region filter selects the non-metadata path. The legacy-backed
`freq-v1` and `recode` do not offer them at all.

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
| `make-bed` | v2 `Geno` for PLINK and single-file BGEN input; shared `GenotypeData` with a dosage source or a legacy single/region filter | metadata slice, legacy marker filters, BGEN decoding slice (`--dosage-call`, `--hard-call-thresh`, `--info`, `--dc`) | no `--geno` | `Geno::DataOperation::MakeBed` or `GenotypeData::save_plink` |
| `freq` | v2 `Geno`, PLINK and BGEN/PGEN input | `--geno`, metadata slice, BGEN decoding slice | `--geno` finite `[0,1]`, default 1 | `Geno::DataOperation::Frequency` |
| `freq-v1` | shared `GenotypeData`, PLINK and dosage sources | legacy marker filters | none | `GenotypeData::save_freq(false)` |
| `freq-x` | v2 `Geno`, PLINK, BGEN and PGEN input | `--geno`, metadata slice | `--geno` finite `[0,1]`, default 1 | `FrequencyX`: X chromosome pinned (`autosome-num+1`), unknown-sex samples excluded |
| `recode` | shared `GenotypeData`, PLINK and dosage sources | `--method`, legacy marker filters | `--method raw\|nomiss\|std`, default `raw`; `std` with dosage is a usage error | `GenotypeData::save_x_mat(nomiss, std)` |
| `recode-transposed` | v2 `Geno`, PLINK, BGEN and PGEN input | `--method`, `--geno`, metadata slice, BGEN decoding slice | `--method` default `nomiss`; `--geno` finite `[0,1]`, default 1 | `RecodeRaw`/`RecodeNomiss`/`RecodeStd` |
| `sum-geno-x` | v2 `Geno`, PLINK only | metadata slice | `--geno` is not offered | `SumGenoX`: X chromosome pinned, genotypes summed by sex |
| `raw-illumina` | `raw_illumina::convert` | `--gencall` | finite `[0,1]`, default 0.7 | raw report conversion |
| `test-covar` | `Covar` module diagnostics | `--qcovar`, `--covar`, `--rcovar`, `--envir`, `--covar-maxlevel` | template positional; design matrices to console | `Covar::test_covar` |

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
| `--test-covar <template>` | `data test-covar <template>` (standalone diagnostic; the joint `fastgwa lr --test-covar` spelling is unchanged) |
| `--bgen <file>` | `--bgen <file>` on `make-bed`/`freq`/`freq-x`/`recode-transposed` (requires `--sample`) |
| `--mbgen <list>` | `--mbgen <list>` on `freq`/`freq-x`/`recode-transposed` (requires `--sample`); rejected on `make-bed` (corrupt reference output) |
| `--pfile <prefix>` | `--pfile <prefix>` on `freq`/`freq-x`/`recode-transposed`; rejected on `make-bed` (no valid raw artifacts) |
| `--mbpfile <list>` | `--mbpfile <list>` on the same actions; rejected on `make-bed` (no valid raw artifacts) |
| `--sample <file>` | `--sample <file>` beside a BGEN source (rejected with every non-BGEN source) |
| `--dosage-call` | `--dosage-call` on the BGEN-backed actions |
| `--hard-call-thresh <t>` | `--hard-call-thresh <t>` on the BGEN-backed actions |
| `--info <bound>` | `--info <bound>` BGEN quality filter |
| `--geno <rate>` | `--geno <rate>` on `freq`/`freq-x`/`recode-transposed` (not on `make-bed`) |
| `--bfile2` | omitted |
| `--ssq` | omitted |
| `--dosage` | omitted; dosage input is spelled `--dosage-mach`, `--dosage-mach-gz` or `--dosage-beagle` |

The data family also claims the v2-parser spellings `--bim` and `--fam`
(their five v2-backed actions are the mapping above) and records `--bed` as
unsupported, because the v2 parser lists it without providing a BED loader:
the raw path fails with its explicit "no genotype file is specified"
diagnostic, so there is no capability to carry.

The omitted spellings are dead flags, not hidden capabilities. Historical
design notes: in the deleted raw-flag parser `--bfile2` only wrote a field
(former `src/cli/LegacyDataOptions.cpp`) that no loader read — it was not a
two-dataset merge; `--ssq` fed `calcu_mu(bool ssq_flag)`, whose parameter is
still never read (`src/data/individual/GenotypeData.cpp`), so it had no
scientific effect and `freq-v1` always writes the plain `.freq`; `--dosage`
was an opaque parser entry (former `src/cli/LegacyOptionSpec.cpp`) without a
module consumer. Nothing at HEAD accepts these spellings: legacy trigger
spellings on a `gcta64 data` command are unknown options and usage errors.
The products of `freq` and `freq-v1` differ by design (`.frq` versus
`.freq`); neither fakes the other.

## Artifacts and differential coverage

The typed implementation must write primary artifacts byte-identical to the
pinned reference binary at the same thread count. Representative cases run at 1 and 4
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

Implementation tests are `cli.data_cli`, `cli.typed_data.artifacts` and
`cli.typed_data.errors`; the artifacts scenario carries the BGEN/PGEN
reference-vs-typed differentials for `make-bed`/`freq`/`freq-x`/
`recode-transposed` (soft-dosage default, `--dosage-call`,
`--hard-call-thresh`, `--mbgen`/`--mbpfile` multi-file, compression and
X-chromosome rows at representative thread counts) plus the missing-sample
and invalid-sample-combination usage errors. Existing oracle tests remain
unchanged, including all failure scenarios (`format.bgen_make_bed_dosage`
and `format.pgen_hardcall` pin the same readers through the typed entry).
The machine-readable companion is the `data` family in
`tests/cli_capability_ledger.json`, checked by `cli.capability_ledger.audit`.

## Other-family capabilities and intentional omissions

BGEN and PGEN input are implemented on the actions listed above. `make-bed`
deliberately stays single-file BGEN only and rejects PGEN, and `sum-geno-x`
stays PLINK-only. The BGEN decoding controls (`--dosage-call`,
`--hard-call-thresh`, `--info`) are offered on the BGEN-backed actions as
described in the decoding slice.

Spellings owned by other families are not claimed here: `--save-pheno` is the
fastGWA output control (`src/cli/FastGwaCli.cpp`; pinned by
`workflow.fastgwa_save_pheno`), and `--nofilter` is a fastGWA spelling with no
data-loader role. `--no-marker` no longer exists in the source tree and is not
carried. The `--save-ram` spelling belongs to the dense GRM pruning path
(`grm prune-big-k --threshold`), not to LD. The data actions carry their own
BGEN `--dc` dosage-compensation control; the GRM manipulation `--dc` belongs
to `grm write`.
