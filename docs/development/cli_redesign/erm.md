# ERM new CLI

Status: **implemented**. The implemented command is `gcta64 erm`, the only entry point: the raw `--make-erm*` flags and the v2 dispatch have been removed from the binary. The pinned legacy reference binary (build-time `GCTA_LEGACY_REFERENCE`) keeps the retired raw spellings only as the historical oracle of the typed differential tests.

`gcta64 erm` requires `--efile <expression-file>` and `--out <prefix>`. `--algorithm` is an integer in {1, 2, 3}, default 1 (standardized probes); 2 is centered probes and 3 is the individual-centered algorithm. `--output-format` is `binary` (default) or `gz`. `--threads` is in [1, 1000]. The legacy mappings are `--make-erm` to the default command, `--make-erm-alg` to `--algorithm`, `--make-erm-gz` to `--output-format gz`, and `--efile` to the same required option.

The parser fills a local typed `ErmOptions`; `ERM::process_main` and the typed runner both call `run_erm_analysis`. The old anonymous static option map is confined to legacy registration and is not used by the typed runner. Expression reading, matrix construction and output code are unchanged.

Help returns 0 and usage errors return 2 before log/data initialization; expression and output failures retain runtime exit 1. `cli.eqtl_cli` pins the grammar and defaults. `cli.typed_eqtl.artifacts` compares `.grm.bin`, `.grm.N.bin`, `.grm.id`, `.grm.gz` and gz IDs byte for byte at 1 and 4 threads for all three algorithms and gz output. Existing `workflow.erm_*` tests remain independent numerical oracles; `cli.typed_eqtl.errors` pins exit and log timing.
