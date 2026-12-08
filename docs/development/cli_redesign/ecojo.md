# eCOJO new CLI

Status: **implemented**. The implemented commands are `gcta64 ecojo select <summary-file>` and `gcta64 ecojo blup <summary-file> <lambda>`, the only entry points: the raw --flag interface and the legacy subcommand spellings have been removed from the binary. The pinned legacy reference binary (build-time `GCTA_LEGACY_REFERENCE`) keeps the retired raw spellings only as the historical oracle of the typed differential tests.

Both actions require `--out` and exactly one expression input: `--efile` for individual-level expression data or `--e-cor` for a precomputed correlation matrix. `select` requires `--efile`; correlation-only selection is rejected rather than reproducing the old path's accidental BLUP fallback. `blup` accepts either input. `--threads` is in [1, 1000].

`select` replaces `--ecojo-slct` and the summary positional replaces `--ecojo`. Its `--p-cutoff` replaces `--ecojo-p`, default 5e-6, finite (0, 0.05]. `--collinearity` replaces `--ecojo-collinear`, default 0.9, finite [0.01, 1.0] (the legacy runtime accepted 1.0 despite its diagnostic saying 0.99).

`blup` replaces `--ecojo-blup`; its positional finite lambda is in [0.01, 0.99]. Selection-only p and collinearity options are rejected on BLUP instead of becoming unread no-ops. Supplying both expression inputs is a usage error instead of silently preferring `--efile`.

The parser fills local `EcojoOptions`; the typed runner calls `run_ecojo_analysis`. The old anonymous static option map belonged to the deleted raw-flag parser and no longer exists. No correlation, selection, joint or BLUP formula changes.

Help returns 0, usage errors return 2 before log/data initialization, and analysis errors return 1 after logging starts. `cli.eqtl_cli` covers defaults, mappings, ranges, non-finite values, input/action interactions and help. `cli.typed_eqtl.artifacts` compares `.slct.ecojo` and `.blup.ecojo` byte for byte at 1 and 4 threads, including collinearity and both expression/correlation BLUP inputs. Existing `workflow.ecojo_*` tests remain numerical and failure oracles; `cli.typed_eqtl.errors` pins exit/log timing and unmatched-probe runtime failure.
