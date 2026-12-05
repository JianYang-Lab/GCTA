# ERM new CLI — migration

Status: **migration**. The implemented command is `gcta64 erm`, the top-level entry since the Phase-1 entry switch. Legacy `--make-erm*` raw flags and v2 dispatch remain unchanged; the former legacy `erm` subcommand spelling now routes to the typed entry.

`gcta64 erm` requires `--efile <expression-file>` and `--out <prefix>`. `--algorithm` is an integer in {1, 2, 3}, default 1 (standardized probes); 2 is centered probes and 3 is the individual-centered algorithm. `--output-format` is `binary` (default) or `gz`. `--threads` is in [1, 1000]. The legacy mappings are `--make-erm` to the default command, `--make-erm-alg` to `--algorithm`, `--make-erm-gz` to `--output-format gz`, and `--efile` to the same required option.

The parser fills a local typed `ErmOptions`; `ERM::process_main` and the typed runner both call `run_erm_analysis`. The old anonymous static option map is confined to legacy registration and is not used by the typed runner. Expression reading, matrix construction and output code are unchanged.

Help returns 0 and usage errors return 2 before log/data initialization; expression and output failures retain runtime exit 1. `cli.eqtl_cli` pins the grammar and defaults. `cli.next_eqtl.artifacts` compares `.grm.bin`, `.grm.N.bin`, `.grm.id`, `.grm.gz` and gz IDs byte for byte at 1 and 4 threads for all three algorithms and gz output. Existing `workflow.erm_*` tests remain independent numerical oracles; `cli.next_eqtl.errors` pins exit and log timing.
