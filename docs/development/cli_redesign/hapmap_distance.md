# HapMap genetic distance — new CLI specification

> **Status: implemented.** The single action is the top-level `gcta64
> hapmap-distance ...` entry, and no other entry point remains: the raw
> `--hapmap-genet-dst` flag has been removed from the binary. It is an
> independent bypass, not a `simu` action and not a genotype workflow. The
> pinned legacy reference binary (build-time `GCTA_LEGACY_REFERENCE`) keeps the
> retired spelling only as the historical oracle of the typed differential
> tests.

## Syntax

    gcta64 hapmap-distance <map-prefix> --bfile <prefix> --out <prefix> [options]

| Option | Type / range | Default | Typed mapping |
|---|---|---|---|
| `<map-prefix>` | positional HapMap filename prefix | required | `map_prefix_` |
| `--bfile` | PLINK binary prefix; only `.bim` is read | required | `input_.bfile_` |
| `--out` | output prefix | required | `runtime_.out_` |
| `--autosome-num` | integer `[1,100]` | 22 | `input_.autosome_num_` |
| `--threads` | integer `[1,1000]` | `OMP_NUM_THREADS`, otherwise 1 | `runtime_.threads_` |

`--mbfile`, dosage inputs, genotype filters and the legacy
`--hapmap-genet-dst` spelling are not accepted. Help exits 0; usage errors
exit 2 before a log or data file is opened. Runtime reader/writer failures
keep their diagnostics and exit 1 with a log.

## Direct bypass

After parsing and runtime setup, the runner calls
`genetic_distance::read_plink_bim(<bfile>.bim)` and then
`genetic_distance::write_hap_map(map_prefix, autosome_num, markers, out)`.
It does not construct `GenotypeData`, read FAM/BED data, apply genotype
filters, instantiate `GWASSimulationWorkflow`, or translate to legacy argv.
This is the same direct algorithm and file naming as the legacy early return.

## Artifact and tests

The primary artifact is `<out>.genetdst`, compared byte for byte with the
retired `--hapmap-genet-dst` invocation on the pinned reference binary at
representative 1 and 4 thread settings. Existing missing-map and malformed-input failure scenarios
remain unchanged.

Implementation tests are `cli.hapmap_distance_cli`,
`cli.typed_hapmap_distance.artifacts` and `cli.typed_hapmap_distance.errors`.
The `hapmap_distance` family in `tests/cli_capability_ledger.json` records
the one legacy flag and is checked by `cli.capability_ledger.audit`.
