# SNP BLUP — new CLI specification

> **Status: implemented.** The single actionless command is available only as
> `gcta64 blup-snp ...`, and the raw `--blup-snp` flag has been removed from
> the binary. It is an independent bypass: it is not a REML slice, not a HE
> regression and not a data conversion, and it consumes individual BLUP files
> written by any run (the REML `--blup` files or user-supplied ones). The
> pinned legacy reference binary (build-time `GCTA_LEGACY_REFERENCE`) keeps
> the retired raw spelling only as the historical oracle of the typed
> differential tests.

## Syntax

    gcta64 blup-snp <indi-blup-file> --out <prefix> (--bfile <prefix> | --mbfile <list>
        | --dosage-mach <dose> <info> | --dosage-mach-gz <dose> <info> | --dosage-beagle <dose> <info>)
        [options]

| Option | Type / range | Default | Typed mapping |
|---|---|---|---|
| `<indi-blup-file>` | positional individual BLUP file, must exist | required | `indi_blup_file_` |
| `--out` | output prefix | required | `runtime_.out_` |
| `--bfile` | PLINK binary fileset prefix | exactly one input | `input_.bfile_` |
| `--mbfile` | file of PLINK binary fileset prefixes | exactly one input | `input_.mbfile_` |
| `--dosage-mach <dose> <info>` | MACH dosage and information files | exactly one input | `dosage_.format_` = Mach |
| `--dosage-mach-gz <dose> <info>` | gzip MACH dosage and information files | exactly one input | `dosage_.format_` = MachGz |
| `--dosage-beagle <dose> <info>` | BEAGLE dosage and information files | exactly one input | `dosage_.format_` = Beagle |
| `--keep`, `--remove` | sample ID files | off | `input_.keep_file_`, `input_.remove_file_` |
| `--extract`, `--exclude` | SNP ID files | off | `input_.extract_file_`, `input_.exclude_file_` |
| `--chr`, `--autosome` | chromosome selection | off | `input_.chr_`, `input_.autosome_` |
| `--maf` | real, finite `[0, 0.5]` | 0 | `input_.maf_` |
| `--max-maf` | real, finite `(0, 0.5]` | 0 (off) | `input_.max_maf_` |
| `--update-ref-allele`, `--update-freq` | marker update files | off | `input_.update_ref_allele_file_`, `input_.update_freq_file_` |
| `--update-sex` | sample sex update file | off | `input_.update_sex_file_` |
| `--autosome-num` | integer `[1,100]` | 22 | `input_.autosome_num_` |
| `--imput-rsq` | real, finite `[0,1]`; dosage only | 0 | `dosage_.imput_rsq_` |
| `--update-imput-rsq` | imputation r² file; dosage only | off | `dosage_.update_imput_rsq_file_` |
| `--threads` | integer `[1,1000]` | `OMP_NUM_THREADS`, otherwise 1 | `runtime_.threads_` |

The input is exactly one of `--bfile`, `--mbfile`, `--dosage-mach`,
`--dosage-mach-gz` or `--dosage-beagle`; zero or several are usage errors.
Help exits 0; help and usage errors return before a log file is created or
any data is read, and usage errors exit 2. Runtime analysis errors keep the
workflow diagnostics and exit 1 with a log. Real-valued options reject NaN,
Inf and overflow, including values that the CLI11 range validators cannot
reject by themselves (`--max-maf` additionally rejects values outside
`(0, 0.5]`, and `--maf` cannot exceed `--max-maf`).

## Dosage rules

The legacy dosage readers ignore the chromosome filters and the imputation
r² options have no PLINK role, so the silent or warning-only legacy
combinations are parse-time usage errors on the new surface:

- `--chr` or `--autosome` with a dosage input is rejected.
- `--imput-rsq` or `--update-imput-rsq` without a dosage input is rejected.

`--update-sex` stays available on both input kinds: the shared loader applies
the sex update before the workflow runs, exactly as the legacy path does.

## Direct workflow

After parsing and runtime setup, the runner maps the typed slices onto the
shared data-layer options and calls the shared genotype loaders (the PLINK
reader for `--bfile`/`--mbfile`, the existing two-file MACH, gzip MACH and
BEAGLE readers otherwise), then loads the positional individual BLUP file
through `GenotypeData::read_indi_blup` in the same order as the legacy path.
It calls `SNPBLUPWorkflow` directly, selecting `Operation::HardCalls` for
PLINK input and `Operation::Dosage` for a resolved dosage source. It does not
run REML or any other fitting, does not convert data formats, and does not
translate to legacy argv.

## Legacy spellings and preserved surfaces

| Legacy | New CLI |
|---|---|
| `--blup-snp <indi-blup-file>` | `blup-snp <indi-blup-file>` positional |

The raw `--blup-snp` trigger no longer exists at HEAD; the pinned legacy
reference binary is the only place where it can still be run, and the typed
differential suite uses it as the historical oracle. Legacy REML and HE flags
(`--reml`, `--reml-bivar`, `--cvblup`, ...) are not options of the new
command; on `gcta64 blup-snp` they are unknown options and usage errors.

## Artifacts and differential coverage

The primary artifact is `<out>.snp.blp`. The typed implementation and the
pinned reference must write it byte for byte at the same thread count;
representative PLINK, MACH and BEAGLE cases run at 1 and 4 threads, with
gzip MACH, the shared sample/marker filters and the dosage `--imput-rsq`
cutoff covered where practical. No numerical normalization or baseline
rewrite is permitted. The new log must reach the SNPBLUP workflow messages
and must not contain the legacy `Accepted options:` echo.

Implementation tests are `cli.blup_snp_cli`, `cli.typed_blup_snp.artifacts`
and `cli.typed_blup_snp.errors`. Existing oracle tests remain unchanged,
including the legacy `blup-snp` scenarios. The machine-readable companion is
the `blup_snp` family in `tests/cli_capability_ledger.json`, checked by
`cli.capability_ledger.audit`.
