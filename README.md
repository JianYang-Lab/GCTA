# GCTA
GCTA (Genome-wide Complex Trait Analysis) is a software package, which was initially developed to estimate the proportion of phenotypic variance explained by all genome-wide SNPs for a complex trait but has been extensively extended for many other analyses of data from genome-wide association studies (GWASs). Please see the software website through the link below for more information.

Software website: https://yanglab.westlake.edu.cn/software/gcta/
License: GPLv3 (some parts of the code are released under LGPL as detailed in the files).


## Credits  
Jian Yang developed the original version (before v1.90) of the software (with supports from Peter Visscher, Mike Goddard and Hong Lee) and currently maintains the software.

Zhili Zheng programmed the fastGWA, fastGWA-GLMM and fastGWA-BB modules, rewrote the I/O and GRM modules, improved the GREML and bivariate GREML modules, extended the PCA module, and improved the SBLUP module.  

Zhihong Zhu programmed the mtCOJO and GSMR modules and improved the COJO module.  

Longda Jiang and Hailing Fang developed the ACAT-V module.  

Jian Zeng rewrote the GCTA-HEreg module.  

Andrew Bakshi contributed to the GCTA-fastBAT module.

Angli Xue improved the GSMR module.

Robert Maier improved the GCTA-SBLUP module.

Wujuan Zhong and Judong Shen programmed the fastGWA-GE module. 

Contributions to the development of the methods implemented in GCTA (e.g., GREML methods, COJO, mtCOJO, MLMA-LOCO, fastBAT, fastGWA and fastGWA-GLMM) can be found in the corresponding publications (https://yanglab.westlake.edu.cn/software/gcta/index.html#Overview).


## Questions and Help Requests
If you have any bug reports or questions please send an email to Jian Yang at <jian.yang@westlake.edu.cn>.


## Compilation

#### Requirements

- CMake 3.16 or later for a manual configure; CMake 3.21 or later for `cmake --preset`.
- Ninja.
- A C++17 compiler: GCC later than 7.0, or Clang later than 8.0.
- Intel MKL on Linux and Windows; GSL on every non-Windows platform.
- Python 3.10+ when the tests are built (the default).

Install the plink-ng submodule before configuring:

```sh
git submodule update --init
```

Most dependencies are fetched by CPM. The current source configuration uses Eigen 3.4.0, Boost 1.86.0, CLI11 2.7.2, fmt 11.2.0, the zlib 1.3.1 headers, zstr 1.2.0, zstd 1.5.6, spdlog 1.15.3, and the SQLite 3.46.0 amalgamation; spdlog reuses the fetched header-only fmt. On Linux and macOS the executable links the system `libz` at run time instead of the fetched copy, because deflate output differs between zlib implementations and gzip artifacts must stay byte-identical to the differential reference. Linux always requires Intel MKL, including on AArch64; OpenBLAS is not wired as a build backend. On macOS the build uses Apple's Accelerate framework. An optional CUDA backend for `gcta::linalg` is available with `-DGCTA_ENABLE_CUDA=ON` on Linux and Windows with the CUDA Toolkit, `cuBLAS` and `cuSOLVER`, and selected per invocation with `--device cuda`; it is unsupported on macOS.

The build files cover Linux, macOS, and Windows. The regression suite in this checkout is validated on Linux x86-64. macOS arm64 also builds and runs it, with per-platform baselines and the limitations listed in `docs/build/build.md`; Windows requires separate validation.

#### Configure and build

On Linux:

```sh
# Example: /opt/intel/oneapi/mkl/latest/lib/cmake/mkl
cmake -DCMAKE_BUILD_TYPE=Release -DMKL_DIR="<your_mkl_cmake_path>" -G Ninja -B build/Release -S .
cmake --build build/Release
```

On Windows, use the provided toolchain file and apply the plink-ng patch in `third_party/` when required:

```sh
cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_TOOLCHAIN_FILE="cmake/win-toolchain.cmake" -DLLVM_ROOT="<your_llvm_path>" -DMKL_DIR="<your_mkl_cmake_path>" -G Ninja -B build/Release -S .
cmake --build build/Release
```

The executable is generated as `build/Release/gcta64`.

#### Test

Regression tests are enabled by default with `GCTA_BUILD_TESTING=ON` and require Python 3.10+:

```sh
ctest --test-dir build/Release --output-on-failure -j 4
```

The suite combines C++ unit tests, Python regression scenarios with independent numerical oracles, format and error paths, 1/4-thread comparisons, and audits (CLI ledger, coding style). Pass `-DGCTA_LEGACY_REFERENCE=<pinned gcta64>` at configure time to also register the differential tests, which compare the legacy CLI against that reference binary artifact by artifact without normalization. New statistical code should be covered before its legacy implementation is removed.

`style.audit` needs `clang-format` and `ruff` on `PATH`; without them the audit is skipped.

For GCC line and branch coverage, install `gcovr` and run:

```sh
tests/run_coverage.sh
```

The script rebuilds `build/Coverage`, runs the complete suite, and writes text, HTML, JSON summary, and Cobertura XML reports under `build/Coverage/coverage`. It fails below 90% total line coverage (`MIN_LINE_COVERAGE`), below 90% line coverage in any source file (`MIN_FILE_LINE_COVERAGE`), or below 70% branch coverage (`MIN_BRANCH_COVERAGE`); branch coverage excludes the exception-handling edges the compiler generates, which no test can reach. Compilation uses 8 parallel jobs by default; the tests also run with 8 parallel jobs because correctness tests are independent and each writes only to its own work directory, while performance measurements such as `tests/benchmark` are never run in parallel. Set `BUILD_JOBS` or `TEST_JOBS` to override (`JOBS` remains a backward-compatible override for test parallelism). `GCOVR`, `GCOV`, and `MKL_DIR` can also be set when the defaults are not appropriate.

The outputs of passed tests are removed when a gate finishes; failed tests keep theirs for debugging. After a plain `ctest` run, `cmake --build build/Release --target test-output-clean` (or `tests/clean_test_output.py --build build/Release`) does the same.

For the AddressSanitizer and UndefinedBehaviorSanitizer run over the integration tests and the unit tests (minus two documented exclusions), plus the LeakSanitizer drivers:

```sh
tests/run_sanitizer.sh
```

#### Install

Set `CMAKE_INSTALL_PREFIX` at configure time when a non-default installation location is needed:

```sh
cmake --install build/Release
```

For a staged installation without writing to the configured prefix:

```sh
DESTDIR=/tmp/gcta-install cmake --install build/Release
```

On Linux, the installed executable locates bundled libraries through `$ORIGIN/../lib` and external libraries, including MKL, through their configured link paths. A separate MKL installation is still required; the installation is not a fully self-contained package.

## Command line

GCTA uses a typed command tree:

```text
gcta64 <command> [options]
```

For example:

```sh
gcta64 grm build --bfile toy --out toy
gcta64 reml univariate --grm toy --pheno toy.pheno --out reml
gcta64 data freq --bfile toy --out toy
```

Run `gcta64 --help` for the available commands and `gcta64 <command> --help`
for family-specific syntax. Commands and options are validated by the typed
parsers; malformed invocations and the retired raw `--flag` entry fail with an
explicit error instead of falling back to a legacy dispatcher. See
[`docs/user/cli_guide.md`](docs/user/cli_guide.md) for the user guide and
shared option slices, and
[`docs/development/cli_specs.md`](docs/development/cli_specs.md) for the
complete per-command option reference.

## Development overview

Sources and headers use mirrored module directories under `src/` and
`include/`. The code is organized into CLI, data, analysis/workflow, linear
algebra, and infrastructure layers, with module-owned CMake definitions.

See `docs/development/dev.md` for the architecture, typed dispatch, build and
verification rules,
[`docs/development/cli_specs.md`](docs/development/cli_specs.md) for the
contract of every typed command family, `docs/development/naming.md` for
coding style, and `docs/development/known_issues.md` for documented defects
and preserved legacy quirks. [`docs/README.md`](docs/README.md) indexes all
documentation. `AGENTS.md` is the build and gate entry point.
[`GLOSSARY.md`](GLOSSARY.md) defines the layer vocabulary,
[`CONTRIBUTING.md`](CONTRIBUTING.md) collects the contribution workflow,
[`docs/user/cli_guide.md`](docs/user/cli_guide.md) documents the typed command
line, and
[`docs/adr/0001-layered-numerical-computation.md`](docs/adr/0001-layered-numerical-computation.md)
records the numerical-layer decision.

## MCP Server

GCTA provides an MCP (Model Context Protocol) server that exposes all GCTA functionality as tools, allowing AI assistants (Claude, Codex, opencode, etc.) to run GCTA analyses via natural language. Every tool drives the typed CLI (`gcta64 <command> [options]`); the retired raw-flag spelling is no longer accepted.

### Quick Start

Most system Python installations are externally managed (PEP 668), so install the dependencies in a virtual environment instead of system Python:

```bash
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r .opencode/gcta-mcp/requirements.txt
python3 .opencode/gcta-mcp/server.py
```

In a source checkout, the server defaults to `build/Release/gcta64` and the
source root. Release-package layouts and custom paths are described in the
MCP README; `GCTA_BINARY_PATH` and `GCTA_WORK_DIR` override the defaults.
`gcta_check` runs `gcta64 --help` to confirm the binary exposes the typed
command tree.

### Configuration

Add the following to your AI tool's MCP configuration, replacing `<GCTA_DIR>` with the full path to the GCTA source checkout. Point `command` at the virtual environment's interpreter (or activate the environment in the shell that starts the client):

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

### Available Tools

| Tool | Typed command | Function |
|------|---------------|----------|
| `gcta_run` | any | Execute GCTA with arbitrary typed arguments |
| `gcta_help` | - | Get GCTA documentation |
| `gcta_check` | `gcta64 --help` | Check GCTA configuration and the typed command tree |
| `gcta_make_grm` | `grm build` | Construct GRM (Genetic Relationship Matrix) |
| `gcta_reml` | `reml univariate` | REML analysis (estimate heritability) |
| `gcta_bivariate_reml` | `reml bivariate` | Bivariate REML (estimate genetic correlation) |
| `gcta_hereg` | `he univariate` | Haseman-Elston regression |
| `gcta_pca` | `grm pca` | Principal component analysis |
| `gcta_mlma` | `mlma model` / `mlma loco` | Mixed linear model association |
| `gcta_cojo` | `cojo select` / `joint` / `cond` / `sblup` | Conditional and joint analysis |
| `gcta_gsmr` | `gsmr` | GSMR Mendelian randomization |
| `gcta_mtcojo` | `mtcojo` | Multi-trait COJO analysis |
| `gcta_fastgwa` | `fastgwa lr` / `mlm` / `exact` / `binary` | fastGWA genome-wide association |
| `gcta_fastbat` | `fastbat gene` / `fastbat set` | fastBAT gene-based test |
| `gcta_simu_qt` | `simu qt` | Simulate quantitative trait |
| `gcta_simu_cc` | `simu cc` | Simulate case-control phenotype |
| `gcta_fst` | `fst` | Fst population differentiation |
| `gcta_make_bed` | `data make-bed` | Data management (format conversion, filtering) |
| `gcta_ld_pruning` | `ld prune` | LD pruning |
| `gcta_ld_score` | `ld score` | LD score calculation |
| `gcta_acat` | `acat` | ACAT gene-based test |
| `gcta_list_files` | - | List files in working directory |
| `gcta_read_file` | - | Read file content |

See `.opencode/gcta-mcp/README.md` for detailed documentation.

