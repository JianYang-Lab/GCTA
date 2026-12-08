# Population genetics and PC — new CLI specification

> **Status: implemented.** `fst` accepts the PLINK and MACH/BEAGLE dosage
> sources registered by the shared dosage slice; `paa` and `ibc` stay
> PLINK-only. The commands are the top-level `gcta64
> paa|ibc|fst|pc|gwas-adj-pc` entries, and no other entry point remains: the
> raw `--paa`, `--ibc*`, `--fst`, `--pc-loading`, `--project-loading` and
> `--gwas-adj-pc*` flags have been removed from the binary. They use CLI11
> typed options and call `PopulationWorkflow`, `PCProjectWorkflow`, or
> `PCAdjustWorkflow` directly. The pinned legacy reference binary (build-time
> `GCTA_LEGACY_REFERENCE`) keeps the retired spellings only as the historical
> oracle of the typed differential tests.

## Syntax and run contract

    gcta64 paa <ancestral-file> [options]
    gcta64 ibc [--all] [options]
    gcta64 fst --subpopulation-file <file> [options]
    gcta64 pc load <pc-file> [options]
    gcta64 pc project <project-file> <pc-count> [options]
    gcta64 gwas-adj-pc <pc-file> <list-file> [options]

The target spellings recorded in the capability ledger are `paa
<ancestral-file>`, `ibc`, `fst`, `pc load <pc-file>`, `pc project <project-file>
<pc-count>`, and `gwas-adj-pc <pc-file> <list-file>`.

Help exits 0. Usage errors exit 2 before opening a log or reading data; runtime
failures retain the workflow diagnostic and exit 1 after opening `<out>.log`.
Every command requires `--out <prefix>` and exactly one genotype source:
`--bfile` or `--mbfile`, or a MACH/BEAGLE dosage pair on `fst`. All commands
accept `--keep`, `--remove`, `--extract`, `--exclude`, `--chr`, `--autosome`,
`--maf`, `--max-maf`, `--update-ref-allele`, `--update-freq`, and `--threads`,
with the shared `NextOptions` semantics. Real-valued options reject NaN and
infinity.

## Actions

### `paa`

`<ancestral-file>` is an existing SNP/ancestral-allele file and maps to
`PopulationWorkflow::Options::ancestral_allele_file_`. The primary artifact is
`<out>.paa`.

### `ibc`

`--all` is false by default and maps to `include_all_`; it replaces the separate
legacy `--ibc-all` trigger. Both forms write `<out>.ibc`.

### `fst`

`--subpopulation-file <file>` is required and maps to `subpopulation_file_`;
`--sub-popu` remains its backward-compatible alias. Moving the legacy
empty-file runtime failure to a usage error makes the required grouping
explicit. The primary artifact is `<out>.fst`.

### `pc load`

`<pc-file>` is the prefix of `.eigenval` and `.eigenvec`; it is deliberately not
an `ExistingFile` option. It maps to `PCProjectWorkflow::Options::pc_file_` with
`Operation::PcLoading` and writes `<out>.pcl`.

### `pc project`

`<project-file>` is the prefix of a `.pcl` file and `<pc-count>` is an integer in
`[1, 1000]`. They map to `project_file_` and `project_n_` with
`Operation::Project`. Primary artifacts are `<out>.proj.eigenvec` and
`<out>.proj.missnp`.

### `gwas-adj-pc`

`<pc-file>` is the eigen-file prefix and `<list-file>` names the target summary
followed by PC-loading summaries. `--window-kb` defaults to 10000 and maps
directly to `PCAdjustWorkflow::Options::window_size_`; the workflow performs the
single kb-to-bp multiplication. `frequency_threshold_` is fixed at 0.2. The
primary artifact is `<out>.pcadj.cma`; existing QC side effects remain
`.badsnps`, `.freq.badsnps`, and `.miss_freq.badsnps` when applicable.

PC-adjust fixtures must have deterministic IDs and no NA-dependent missing-ID
case. The known nondeterminism is not fixed or normalized by this CLI slice.

## Legacy mapping and interactions

| Legacy | New command/option |
|---|---|
| `--paa <file>` | `paa <file>` |
| `--ibc` | `ibc` |
| `--ibc-all` | `ibc --all` |
| `--fst --sub-popu <file>` | `fst --subpopulation-file <file>` (alias `--sub-popu`) |
| `--pc-loading <prefix>` | `pc load <prefix>`; also the PC prefix of `gwas-adj-pc` |
| `--project-loading <prefix> <n>` | `pc project <prefix> <n>` |
| `--gwas-adj-pc <list>` | `gwas-adj-pc <pc-prefix> <list>` |
| `--gwas-adj-pc-wind <kb>` | `--window-kb <kb>` |

Separate actions remove legacy trigger precedence. The shared loader preserves
sample/marker filters and the `--chr`/`--autosome` interaction. No scientific
baseline or failure scenario is removed.

## Verification

`cli.population_cli` covers parser defaults, every positional and option,
shared filters, help, usage errors, and NaN/Inf rejection.
`cli.typed_population_pc.artifacts` compares legacy and typed primary artifacts
byte for byte with representative 1/4-thread runs. `cli.typed_population_pc.errors`
pins help 0, usage 2 without a log, and runtime 1 with a log. Existing numerical
and legacy differential oracles remain unchanged.
