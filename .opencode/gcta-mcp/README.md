# GCTA MCP Server

Expose all GCTA functionality to AI tools (Claude, Codex, opencode, etc.) via the MCP (Model Context Protocol) protocol, enabling users to invoke various GCTA analysis functions through natural language conversations.

Every tool drives the typed GCTA CLI (`gcta64 <command> [options]`). The
retired raw-flag spelling (`gcta64 --bfile ... --make-grm ...`) is no longer
accepted by the binary.

## Directory Structure and Defaults

In the source tree, the server is under `.opencode/gcta-mcp/` and uses the
CMake Release binary and source root by default:

```
GCTA/
├── build/Release/gcta64
├── .opencode/gcta-mcp/
│   ├── server.py
│   ├── pyproject.toml
│   ├── requirements.txt
│   └── README.md
└── tests/data/gcta_legacy/
```

A release package can instead keep `gcta` and `gcta-mcp/` in the same
directory. In that layout, the defaults remain `../gcta` relative to
`server.py` and the package root as the working directory.

`GCTA_BINARY_PATH` and `GCTA_WORK_DIR` override both layouts. The server does
not build GCTA; build `gcta64` first or point it at an existing binary.

## Installation

### 1. Create a virtual environment and install Python dependencies

Most system Python installations are marked externally managed (PEP 668), so
`pip install` outside a virtual environment fails with
`error: externally-managed-environment`. Create a virtual environment first:

```bash
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r .opencode/gcta-mcp/requirements.txt
```

Point the MCP client at the environment's interpreter
(`<GCTA_DIR>/.venv/bin/python`), or activate the environment in the shell that
starts the client.

### 2. Build GCTA (if needed)

Follow the root README's CMake Release build instructions, then verify the
typed entry:

```bash
build/Release/gcta64 --help
```

The help output starts with `Usage: gcta64 <command> [options]`.

### 3. Verify

With the virtual environment active:

```bash
python3 .opencode/gcta-mcp/server.py
```

If you see the "GCTA MCP Server starting..." message, the server has started
successfully.

## Configuration in AI Tools

Replace `<GCTA_DIR>` below with the full path to the `GCTA` folder.

### Claude Desktop

Edit `~/Library/Application Support/Claude/claude_desktop_config.json` (macOS) or the corresponding config file for your platform:

```json
{
  "mcpServers": {
    "gcta": {
      "command": "<GCTA_DIR>/.venv/bin/python",
      "args": ["<GCTA_DIR>/.opencode/gcta-mcp/server.py"]
    }
  }
}
```

### opencode

Edit `opencode.json`:

```json
{
  "mcp": {
    "gcta": {
      "type": "local",
      "command": ["<GCTA_DIR>/.venv/bin/python", "<GCTA_DIR>/.opencode/gcta-mcp/server.py"],
      "enabled": true
    }
  }
}
```

### Codex (OpenAI)

Edit `~/.codex/config.json`:

```json
{
  "mcpServers": {
    "gcta": {
      "command": "<GCTA_DIR>/.venv/bin/python",
      "args": ["<GCTA_DIR>/.opencode/gcta-mcp/server.py"]
    }
  }
}
```

## Environment Variables (Optional)

| Variable | Description | Default |
|----------|-------------|---------|
| `GCTA_BINARY_PATH` | Path to the GCTA binary | `build/Release/gcta64` in the source tree; `../gcta` in a release package |
| `GCTA_WORK_DIR` | Working directory (where input/output files reside) | Source or release package root |
| `GCTA_TIMEOUT` | Execution timeout (seconds) | `3600` |

## Typed CLI

Every tool translates its arguments into a typed argv list, for example:

```bash
gcta64 grm build --bfile test --out test_grm --threads 4
gcta64 reml univariate --grm test_grm --pheno test.phen --out test_reml
gcta64 mlma loco --bfile test --grm test_grm --pheno test.phen --out test_mlma
```

Run `gcta64 --help` for the command list and `gcta64 <command> --help` for the
options of one command. `gcta_run` accepts exactly these typed arguments
(shell quoting applies); the other tools expose the common subset directly.

## Tool List

This MCP service provides 23 tools covering all major GCTA analysis functions:

| Tool | Typed command | Function |
|------|---------------|----------|
| `gcta_run` | any | Generic execution (arbitrary typed arguments) |
| `gcta_help` | - | Get GCTA documentation |
| `gcta_check` | `gcta64 --help` | Check GCTA configuration and the typed command tree |
| `gcta_make_grm` | `grm build` | Build GRM (Genetic Relationship Matrix) |
| `gcta_reml` | `reml univariate` | REML analysis (estimate variance components/heritability) |
| `gcta_bivariate_reml` | `reml bivariate` | Bivariate REML (estimate genetic correlation) |
| `gcta_hereg` | `he univariate` | HE regression analysis |
| `gcta_pca` | `grm pca` | Principal component analysis |
| `gcta_mlma` | `mlma model` / `mlma loco` | Mixed linear model association analysis |
| `gcta_cojo` | `cojo select` / `cojo joint` / `cojo cond` / `cojo sblup` | Conditional and joint analysis |
| `gcta_gsmr` | `gsmr` | GSMR Mendelian randomization |
| `gcta_mtcojo` | `mtcojo` | Multi-trait COJO analysis |
| `gcta_fastgwa` | `fastgwa lr` / `mlm` / `exact` / `binary` | fastGWA genome-wide association analysis |
| `gcta_fastbat` | `fastbat gene` / `fastbat set` | fastBAT gene-level or set-level association test |
| `gcta_simu_qt` | `simu qt` | Simulate quantitative traits |
| `gcta_simu_cc` | `simu cc` | Simulate case-control phenotypes |
| `gcta_fst` | `fst` | Fst population differentiation analysis |
| `gcta_make_bed` | `data make-bed` | Data management (format conversion, filtering) |
| `gcta_ld_pruning` | `ld prune` | LD pruning |
| `gcta_ld_score` | `ld score` | LD score calculation |
| `gcta_acat` | `acat` | ACAT gene-level test |
| `gcta_list_files` | - | List files in working directory |
| `gcta_read_file` | - | Read file contents |

## Usage Examples

Once configured, you can use natural language requests in AI tools:

> "Build a GRM using the test dataset with output prefix test_grm"

From the source root, the AI can call
`gcta_make_grm(bfile="tests/data/gcta_legacy/test", out="test_grm")`, which
runs `gcta64 grm build --bfile tests/data/gcta_legacy/test --out test_grm`.

> "Perform REML analysis on test_grm with phenotype file tests/data/gcta_legacy/test.phen"

The AI will call
`gcta_reml(grm="test_grm", pheno="tests/data/gcta_legacy/test.phen", out="test_reml")`,
which runs `gcta64 reml univariate --grm test_grm --pheno ... --out test_reml`.

> "Read the contents of test_reml.hsq"

The AI will call `gcta_read_file(filepath="test_reml.hsq")`.

> "Run a command the dedicated tools do not wrap"

The AI will call `gcta_run` with typed arguments, for example
`gcta_run("grm pca 10 --grm test_grm --out test_pca")`.

## Technical Details

- The source-tree default is the CMake target `gcta64`; its linkage and runtime
  requirements are determined by the selected GCTA build configuration and
  dependencies, not by this MCP service.
- The MCP service uses the Python `mcp` 1.x FastMCP API; both dependency
  files constrain the package to `mcp>=1.0.0,<2.0.0`.
- Tools build a Python `list[str]` argv and pass it to `subprocess.run`
  without re-splitting, so paths with spaces stay intact. Only `gcta_run`
  splits its arbitrary argument string, using `shlex.split()`.
- Relative input and output paths are resolved from `GCTA_WORK_DIR`.
- `tests/regression/test_mcp_server.py` captures every tool's argv, checks it
  against the typed command grammar (no retired raw flags), and runs
  representative tools against the built binary, so the server cannot quietly
  drift back to the retired CLI.
- `pyproject.toml` exposes the same server through the `gcta-mcp` console
  script after installation; direct `python3 server.py` execution is also
  supported. Automatic source/release path detection applies to those two
  on-disk layouts, so set `GCTA_BINARY_PATH` and, when needed,
  `GCTA_WORK_DIR` for an installed console script.

## License

Refer to the GCTA root README and the license notices in the corresponding
source files. This MCP documentation does not alter those licenses.
