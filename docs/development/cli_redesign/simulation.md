# GWAS simulation — new CLI specification

> **Status: implemented.** The commands are the top-level `gcta64 simu
> qt|cc ...` entry, and no other entry point remains: the raw `--simu-*` flags
> and the former `simu` subcommand spelling have been removed from the binary.
> CLI11 fills a typed `SimulationCommand`; the runner uses the shared PLINK or
> dosage loader and invokes `GWASSimulationWorkflow` directly. The pinned
> legacy reference binary (build-time `GCTA_LEGACY_REFERENCE`) keeps the
> retired spellings only as the historical oracle of the typed differential
> tests.

## Syntax and run contract

    gcta64 simu qt [options]
    gcta64 simu cc <cases> <controls> [options]

`--out` and `--causal <file>` are required. Exactly one genotype source is
required: `--bfile`, `--mbfile`, `--dosage-mach <dose> <info>`,
`--dosage-mach-gz <dose> <info>` or `--dosage-beagle <dose> <info>`. Dosage
input goes through the shared `GenotypeData` loader, like the retired raw
path; BGEN/PGEN input is not part of this family.

Help exits 0. Usage errors exit 2 before opening a log or reading data;
runtime workflow errors exit 1 with the existing diagnostics and log. Every
real-valued option rejects NaN and Inf. Legacy `--simu-*` spellings are not
accepted inside the new command.

## Shared options

The commands use the established `--keep`, `--remove`, `--extract`,
`--exclude`, `--chr`, `--autosome`, `--autosome-num`, `--maf`, `--max-maf`,
`--update-ref-allele`, `--update-freq` and `--threads` options with the shared
loader semantics. `--maf` is finite in `[0,0.5]`, `--max-maf` is finite in
`(0,0.5]`, `--maf` cannot exceed `--max-maf`, and `--autosome-num` is in `[1,100]`.

## Simulation options

| Option | Type / range | Default | `GWASSimulationWorkflow::Options` |
|---|---|---|---|
| `--rep` | integer `[1,10000]` | 1 | `replicates_` |
| `--hsq` | finite real `[0,1]` | 0.1 | `heritability_` |
| `--prevalence` | finite real `[0.0001,0.5]`, `cc` only | 0.1 | `prevalence_` |
| `--causal` | existing QTL/causal-locus file | required | `qtl_file_` |
| `--seed` | finite real `>100`, at most `INT_MAX` | current random negative seed | `seed_` truncated to integer when explicitly given |
| `--effect-model` | `0` or `1` | 0 | `effect_model_` |
| `--em-bayes-b` | flag | off | `em_bayes_b_` |
| `--output-causal` | flag; requires `--em-bayes-b` | off | `output_causal_` |

`cc` positional case and control counts must each be at least 10 and map to
`case_count_` and `control_count_`. They remain zero for `qt`, which is how
the existing workflow distinguishes quantitative from case-control output.
`--prevalence` is not registered for `qt`.

The current K12 seed semantics are preserved. An explicit seed drives both
unspecified QTL effects and phenotype generation; like the legacy real-to-int
assignment, a fractional value is truncated after validation. When `--seed` is absent,
the runner uses the same time-derived random negative default the retired raw
path used; the parser itself performs no random or I/O work.
`--output-causal` without emBayesB was ineffective in legacy and is therefore
a usage error in the new interface.

## Legacy mapping

| Legacy | New CLI |
|---|---|
| `--simu-qt` | `simu qt` |
| `--simu-cc <cases> <controls>` | `simu cc <cases> <controls>` |
| `--simu-rep` | `--rep` |
| `--simu-hsq` | `--hsq` |
| `--simu-k` | `--prevalence` on `cc` |
| `--simu-causal-loci` | `--causal` |
| `--simu-seed` | `--seed` |
| `--simu-eff-mod` | `--effect-model` |
| `--simu-embayesb` | `--em-bayes-b` |
| `--simu-ouput-causal` | `--output-causal` (legacy misspelling intentionally not carried over) |

The independent HapMap conversion is not a simulation action; see
`hapmap_distance.md` for `gcta64 hapmap-distance`.

## Artifacts and differential coverage

For the same explicit seed and thread count, typed and pinned-reference runs
must match `.phen` and `.par` byte for byte. emBayesB runs compare `.emb` and
`.par` (they do not write `.phen`), both with default causal-SNP removal and
with `--output-causal`.
Generated effects, zero heritability and effect model 1 have explicit pairs,
with representative 1/4-thread runs.

The pinned-reference manifest already compares only `.par` for its three
simulation scenarios because the reference ignores the seed. That exception
is not expanded and is not used by these typed-versus-reference differential
tests. No scientific baseline or failure expectation is rewritten.

Implementation tests are `cli.simulation_cli`, `cli.typed_simu.artifacts` and
`cli.typed_simu.errors`; existing `workflow.simu_*` and error tests remain.
The `simulation` family in `tests/cli_capability_ledger.json` is audited by
`cli.capability_ledger.audit`.
