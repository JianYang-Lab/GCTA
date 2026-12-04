---
name: gcta-development
description: Use when working on the GCTA (Genome-wide Complex Trait Analysis) C++ codebase — adding/modifying analysis modules, command-line options, genotype/phenotype/GRM processing, or debugging build issues. Covers the v2 module system in src/, the legacy CLI driver (src/cli) with its GenotypeData-based workflow drivers, the CMake/CPM build, the Logger singleton, OpenMP threading, and the option-registration dispatch pattern.
---

# GCTA Development Skill

## What is GCTA

GCTA (Genome-wide Complex Trait Analysis) is a C++ command-line tool for
genome-wide association study (GWAS) analyses: estimating genetic variance
components (GREML), constructing genetic relationship matrices (GRM),
mixed-model association (fastGWA / MLMA), conditional/joint analysis (COJO),
Mendelian randomization (GSMR), and more. Output is a `.log` file plus
analysis-specific binary/text outputs.

- Upstream docs: https://yanglab.westlake.edu.cn/software/gcta/
- Entry point: `src/main.cpp` -> `main()`.

## Repository layout

```
src/main.cpp         v2 option parsing and dispatch entry point.
src/cli/             legacy command-line parsing and dispatch (LegacyOptionSpec.cpp,
                     LegacyOptions.cpp).
src/data/individual/ v2 phenotype, marker, genotype, and covariate processing, plus
                     reference-genotype access and the shared GenotypeData state used
                     by the legacy CLI workflows; formats/ holds the PLINK/BGEN
                     readers and writers.
src/data/summary/    association summary statistics and output.
src/analysis/        analysis families (reml, he, grm, mlma, fastgwa, cojo, fastbat,
                     ld, pca, population, mendelian_randomization, eqtl, simulation,
                     stat), including the legacy CLI workflow drivers (*Workflow.cpp).
src/infra/           Logger (spdlog-backed), string/vector/file utilities, system and
                     memory info, numeric backend and matrix inverse, threading,
                     and the zlib stream wrapper.
include/             headers in matching analysis/cli/data/infra directories.
third_party/       plink-ng (git submodule), Pgenlib, zstd wrapper.
cmake/          CPM.cmake, toolchain files.
resources/      desktop entry + icons.
scripts/        HPC and macOS helper scripts.
docs/           development guide (docs/development/dev.md), known issues
                (docs/development/known_issues.md), build docs, change notes and the
                Sphinx-style manual.
tests/          unit tests, regression scripts, CLI ledger and differential harness.
```

The executable target is `gcta64`, built from `src/main.cpp` plus one static
library per `.cpp` file auto-globbed recursively from `src/`. There is no
separate legacy library any more: `src/cli/LegacyOptions.cpp` becomes the
`legacyoptions` library, whose CMake link list names every driver it dispatches to.
Legacy flags and the v2 supported-flag list are declared in `src/cli/LegacyOptionSpec.cpp`; v2 tokenization uses the same table through its `Opaque`/`Any` entries.

Known defects and preserved legacy quirks are listed in `docs/development/known_issues.md`. Read it before changing analysis code, and do not "fix" a preserved legacy quirk without an explicit decision: the legacy CLI must stay byte-identical to the pinned reference binary.

## Two-layer architecture (IMPORTANT)

GCTA has TWO coexisting code generations. Understand which one you are touching:

1. **v2 ("mock layer")** — `src/{data/individual,data/summary,analysis,infra}/` + matching `include/` directories.
   - Modular: each module is a class (`Pheno`, `Marker`, `Geno`, `Covar`,
     `GRM`, `FastFAM`, `LD`) with static `registerOption(options)` and
     `processMain()` methods.
   - `src/main.cpp` builds an `options` map from argv, then calls each
     module's `registerOption`. A module returns 1 to claim the "main" slot;
     `processMains[mains[0]]()` then dispatches. Only ONE main module per run.
   - v2 uses bitwise genotype processing (uint64_t blocks), `AsyncBuffer`
     for I/O, and the global `Logger` singleton (`LOGGER`).
   - The v2 supported-flag list is generated from the declaration table in
     `src/cli/LegacyOptionSpec.cpp`, and v2 argument tokenization uses that
     table through `Opaque`/`Any` entries. Anything else falls through to the
     legacy CLI path; module registration and dispatch are unchanged.

2. **Legacy CLI analyses** — `src/cli/LegacyOptions.cpp` + workflow drivers in
   `src/analysis/`.
   - `option(argc, argv)` parses the command line through the authoritative
     declaration table in `src/cli/LegacyOptionSpec.cpp`; the same table
     supplies the v2 supported-flag list and the ledger audit reads it
     directly. `src/cli/LegacyOptions.cpp` handles the `gcta` sentinel and
     invalid-option error, then validates conflicting options, reads the
     genotype data into a `GenotypeData` object and dispatches through small
     `runX` lambdas.
   - Each terminal analysis is a driver class deriving from
     `data/individual/GenotypeData` with an `Options` struct (parsed flag values) and
     `run()`; it takes over the genotype state with
     `std::move(*pter_gcta)` and never forwards back:

     | Driver | Operations |
     |---|---|
     | `GRMConstructionWorkflow` | `--make-grm` (hard calls, dominance, X chromosome) |
     | `GRMWorkflow` | filtered GRM write, big-K pruning, PCA |
     | `PCProjectWorkflow` | `--pc-loading`, project loading |
     | `UnivariateREMLWorkflow`, `BivariateREMLWorkflow`, `HEAnalysis` | GREML, bivariate REML, HE regression |
     | `MLMAWorkflow` | `--mlma`, `--mlma-loco` |
     | `LDWorkflow` | LD blocks, mean r², multi-set, region, max r², pruning |
     | `PopulationWorkflow` | `--paa`, `--ibc`, `--fst` |
     | `GWASSimulationWorkflow` | `--simu-qt`, `--simu-cc` |
     | `SNPBLUPWorkflow` | `--blup-snp` (hard calls and dosage) |
     | `COJOWorkflow` | `--cojo-slct`, `--cojo-cond`, `--cojo-sblup`, `--cojo-joint` |
     | `SBATWorkflow`, `MBATWorkflow` | fastBAT and mBAT-combo (gene, set, segment) |
     | `PCAdjustWorkflow` | `--gwas-adj-pc` |

   - `GenotypeData` (`include/data/individual/GenotypeData.h`, implemented in
     `src/data/individual/GenotypeData.cpp`, `GenotypeGRM.cpp`, `GenotypeMKL.cpp` and
     `GenotypeSummary.cpp`) owns the shared PLINK/dosage sample, marker,
     genotype and GRM state and exposes the readers, filters, recoding, GRM
     and summary-statistics operations (`init_summary_statistics`,
     `read_snp_sets`, `make_XMat_subset`, `makex_eigenVector`, ...) as
     protected members. Drivers use these directly through inheritance.
   - The drivers use Eigen dense/sparse matrices; the numerical kernels
     (`COJO`, `SBLUP`, `SBAT`, `MBAT`, `REML*`, `LD*`, ...) are plain
     functions in `src/analysis/<family>/` and the drivers only sequence them.

**Dispatch flow:**
```
main() -> translateSubcommand()   // new subcommands -> canonical legacy flags
       -> parse argv into options map
       -> for each v2 module: registerOption(options)  // returns 1 if it claims main
       -> if any module claimed main AND all flags are in supported_flagsV2:
              processMains[mains[0]]()   // v2 path
          else:
              option(argc, argv)         // legacy CLI path
```

## Module registration pattern (v2)

To add a new v2 module or understand an existing one:

1. **Header** (`include/analysis/<family>/Foo.h`): declare a class with:
   ```cpp
   static int registerOption(map<string, vector<string>>& options_in);
   static void processMain();
   ```
2. **Source** (`src/analysis/<family>/Foo.cpp`): implement `registerOption` to scan `options_in`
   for this module's flags and return `1` if a main action is requested (or
   `0` if the module only contributes data). Implement `processMain` as the
   entry point executed by `main()`.
3. **Wire into `src/main.cpp`:**
   - Add the class name to `module_names`.
   - Add `Foo::registerOption` to `registers`.
   - Add `Foo::processMain` to `processMains`.
   - Mark any new flags as v2 in the declaration table.

The `module_names` vector order matters — it defines registration order.
Modules that produce shared data (Pheno, Marker, Geno, Covar) are registered
before consumers (GRM, FastFAM, LD).

## Logger (global singleton)

`include/infra/Logger.h` + `src/infra/Logger.cpp`. Accessed via the `LOGGER` macro. The sinks are provided by spdlog through a pimpl, so `Logger.h` must stay free of spdlog includes.
- `LOGGER.i(level, msg)` / `LOGGER.w(...)` / `LOGGER.e(level, msg)` —
  `e` logs an error and EXITS the program.
- `LOGGER.m(level, msg)` — terminal-only message (not written to log file).
- `LOGGER.l(level, msg)` — log-file-only.
- `LOGGER.p(level, msg)` — progress (single-line, terminal only).
- `LOGGER << value` — stream-style output.
- `LOGGER.open(filename)` opens the log file; called from `main()` after
  option parsing using `<out>.log`.
- `LOGGER.ts(marker)` / `LOGGER.tp(marker)` — timestamp start/elapsed.

## Option parsing conventions

- All CLI flags use `--flag` prefix; values are positional following the flag.
- New top-level subcommands must be `argv[1]` and are translated to canonical
  legacy flags by `cli::translateSubcommand` (`src/cli/Subcommand.cpp`) before
  the ACAT pre-scan and normal parsing. The remaining options pass through in
  order; raw `--flag` invocations are unchanged. Recognized syntax:
  - `gcta64 make-grm [options]` -> `--make-grm [options]`
  - `gcta64 greml [options]` -> `--reml [options]`; `gcta64 greml bivar [trait1 trait2] [options]` -> `--reml-bivar [trait1 trait2] [options]`
  - `gcta64 mlma [options]` -> `--mlma [options]`; `gcta64 mlma loco [options]` -> `--mlma-loco [options]`
  - `gcta64 cojo select|joint [options]` -> `--cojo-slct|--cojo-joint [options]`
  - `gcta64 cojo cond <snplist> [options]` -> `--cojo-cond <snplist> [options]`
  - `gcta64 cojo sblup <lambda> [options]` -> `--cojo-sblup <lambda> [options]`
  - `gcta64 fastbat gene <ma> <gene-list> [options]` -> `--fastBAT <ma> --fastBAT-gene-list <gene-list> [options]`
  - `gcta64 fastbat set <ma> <set-list> [options]` -> `--fastBAT <ma> --fastBAT-set-list <set-list> [options]`
  - `gcta64 fastbat segment <ma> [size] [options]` -> `--fastBAT <ma> --fastBAT-seg [size] [options]`
  - `gcta64 he [options]` -> `--HEreg [options]`; `gcta64 he bivar [trait1 trait2] [options]` -> `--HEreg-bivar [trait1 trait2] [options]`
  - `gcta64 pca [pc-count] [options]` -> `--pca [pc-count] [options]`
  - `gcta64 pc-loading <pc-file> [options]` -> `--pc-loading <pc-file> [options]`
  - `gcta64 project-loading <pc-file> <pc-count> [options]` -> `--project-loading <pc-file> <pc-count> [options]`
  - `gcta64 gwas-adj-pc <pc-file> <list-file> [options]` -> `--pc-loading <pc-file> --gwas-adj-pc <list-file> [options]`
  - `gcta64 fst [options]` -> `--fst [options]`
  - `gcta64 paa <ancestral-file> [options]` -> `--paa <ancestral-file> [options]`
  - `gcta64 ibc [options]` -> `--ibc [options]`
  - `gcta64 blup-snp <indi-blup-file> [options]` -> `--blup-snp <indi-blup-file> [options]`
  - `gcta64 ld blocks <snplist>|prune <rsq>|score|score-multi <set-list>|score-region [size]|max-rsq [options]` -> `--ld <snplist>|--ld-pruning <rsq>|--ld-score|--ld-score-multi <set-list>|--ld-score-region [size]|--ld-max-rsq [options]`
  - `gcta64 gsmr <exposure-list> <outcome-list> [options]` -> `--gsmr-file <exposure-list> <outcome-list> [options]`
  - `gcta64 mtcojo <trait-list> [options]` -> `--mtcojo-file <trait-list> [options]`
  - `gcta64 ecojo select <ma> [options]` -> `--ecojo-slct --ecojo <ma> [options]`; `gcta64 ecojo blup <ma> <lambda> [options]` -> `--ecojo-blup <lambda> --ecojo <ma> [options]`
  - `gcta64 erm <expression-file> [options]` -> `--make-erm --efile <expression-file> [options]`; `gcta64 erm gz <expression-file> [options]` -> `--make-erm-gz --efile <expression-file> [options]`; `gcta64 erm alg <1|2|3> <expression-file> [options]` -> `--make-erm-alg <1|2|3> --efile <expression-file> [options]`
  - `gcta64 simu qt [options]` -> `--simu-qt [options]`; `gcta64 simu cc <cases> <controls> [options]` -> `--simu-cc <cases> <controls> [options]`
- `src/main.cpp` parses argv into `map<string, vector<string>> options`,
  where each key is a flag and the value is the list of arguments until the
  next `--flag`.
- `--out` is required (defaults to `"output"` with a warning). The log file
  is `<out>.log`.
- `--thread-num` / `--threads` / `OMP_NUM_THREADS` env var control OpenMP
  thread count.
- Modules store parsed options in static `map<string, string> options` and
  `map<string, double> options_d` members.

## Threading

- OpenMP is used throughout (`#pragma omp parallel`, `omp_set_num_threads`).
- `src/infra/ThreadPool.cpp` provides a custom thread pool for task-based
  parallelism.
- Thread count is read from `OMP_NUM_THREADS` env var or `--thread-num` /
  `--threads` CLI flags.
- On macOS, OpenMP requires libomp from Homebrew (`/opt/homebrew/opt/libomp`).

## Build system

- **CMake** >= 3.16, C++17 standard.
- **CPM** (CMake Package Manager) fetches dependencies:
  - zlib 1.3.1, Eigen 3.4.0, Spectra 1.1.0, zstd 1.5.6, Boost 1.86.0,
    sqlite3 3460000.
- **External dependencies** (must be installed manually):
  - Intel MKL (Linux/Windows) or Accelerate/OpenBLAS (macOS).
  - GSL (GNU Scientific Library) — Linux only.
  - plink-ng submodule: `git submodule update --init`.
- **Build commands:**
  ```sh
  # Linux
  cmake -DCMAKE_BUILD_TYPE=Release -DMKL_DIR="<mkl_cmake_path>" -G Ninja -B build/Release -S .
  cmake --build build/Release

  # macOS (Apple Silicon)
  cmake -DCMAKE_BUILD_TYPE=Release -G Ninja -B build/Release -S .
  cmake --build build/Release
  ```
- Every `.cpp` under `src/` is compiled into its own static library by a
  recursive glob and linked into the `gcta64` executable. Dependencies between
  libraries are declared with `target_link_libraries` in the top-level
  `CMakeLists.txt`; the `legacyoptions` link list names every legacy workflow
  driver.
- On Linux, `EIGEN_USE_MKL_ALL` is defined for every target and every library
  carries the MKL link interface. Do not rely on including `infra/numeric_backend.h` in a
  single file to select the MKL backend: weak Eigen template instantiations
  are shared across objects at link time, so a mixed configuration makes the
  numerics depend on link order.
- `compile_commands.json` is generated and copied to the source root for
  IDE/clangd integration.

## Key data types

- **`GenoBuf`** (`include/data/individual/Geno.h`): buffered genotype block with allele
  frequencies, missing-data bits, and centered/standardized genotype vectors.
- **`GenoBufItem`**: per-marker extracted genotype result (geno vector,
  missing bits, af, mean, sd, info, nValidN, nValidAllele).
- **`MarkerInfo`** / **`MarkerParam`** (`include/data/individual/Marker.h`): SNP metadata
  (chr, name, pd, alleles, A_rev) and BGEN parsing parameters.
- **`PhenoMask`** (`include/data/individual/Pheno.h`): bitmask + shift for phenotype flags.
- **`GenotypeData`** (`include/data/individual/GenotypeData.h`): shared legacy sample,
  marker, genotype and GRM state; base class of every legacy workflow driver.
  `GenotypeData::SummaryStatistics` holds GWAS summary statistics matched to
  the retained markers (used by COJO, fastBAT and mBAT).
- **Eigen types**: `eigenMatrix`, `eigenVector` (`include/data/individual/GenotypeData.h`)
  and `eigenSparseMat` (`include/analysis/grm/SparseComponents.h`) — dense types are
  double or float based on the `SINGLE_PRECISION` define.
- **Statistics**: `Distributions` (chi-square, incomplete beta, Student t,
  Benjamini-Hochberg, weighted chi-square), `LiabilityScale`, `StatLib`
  including the descriptive statistics and `nearlyEqual` (`include/analysis/stat/`),
  `RandomNormal` (`include/infra/random_normal.h`), and the string and vector
  helpers in `include/infra/string_utils.h` and `include/infra/vector_utils.h`
  (`splitFields`, `lookupIndices`, `beforeFirst`, `toUpper`, `argsort`, ...).

## Genotype file formats

v2 `Geno` class supports:
- **PLINK 1 binary** (`.bed`/`.bim`/`.fam`): bitwise processing, 64-bit
  block extraction.
- **BGEN** (`.bgen` + `.sample`): requires `--sample` option when using
  `--bgen` or `--mbgen`.
- **PLINK 2** (`.pgen`/`.pvar`/`.psam`): via the plink-ng pgen library
  in `third_party/`.

Multi-file input: `--bfile` (single) / `--mbfile` (multi); `--pfile` /
`--mpfile`; `--bgen` / `--mbgen`.

## ACAT module

The ACAT (Aggregated Cauchy Association Test) module has special handling in
`src/main.cpp` (lines ~107-148): if `--acat` is passed with `--gene-list`
and `--snp-list`, it calls `acat_func()` directly and exits before the normal
option dispatch. The ACAT implementation is in `src/analysis/fastbat/acat.c` /
`include/analysis/fastbat/acat.hpp`.

## Common development tasks

### Adding a new CLI option to an existing v2 module

1. Mark the flag as v2 in `src/cli/LegacyOptionSpec.cpp`.
2. In the module's `registerOption`, check for the flag in `options_in` and
   store its value(s) in the module's static `options` map.
3. Use the parsed value in `processMain` or the module's processing methods.

### Adding a new v2 module

1. Create `include/analysis/<family>/Foo.h` and `src/analysis/<family>/Foo.cpp` following the registration
   pattern above.
2. Add the module to `module_names`, `registers`, and `processMains` in
   `src/main.cpp`.
3. Mark any new flags as v2 in the declaration table.
4. The new `.cpp` will be auto-globbed into a library by CMake.

### Modifying legacy CLI functionality

1. Flag declarations, including v2 support, live in
   `src/cli/LegacyOptionSpec.cpp`; option conflicts and dispatch live in
   `src/cli/LegacyOptions.cpp`; the analysis itself lives in the matching
   `src/analysis/*/*Workflow.cpp` driver. Add new flags to the declaration table
   and record them in `tests/cli_ledger.json`.
2. Shared readers, filters, recoding, GRM or summary-statistics operations
   belong in `GenotypeData` (`src/data/individual/GenotypeData.cpp` and its siblings),
   not in a driver or in the CLI file.
3. Legacy CLI behavior is checked byte-for-byte against a pinned reference
   binary (`GCTA_LEGACY_REFERENCE`, scenarios in
   `tests/legacy_differential.json`). Do not normalize numeric, text or
   sentinel differences, and do not fix legacy quirks inside a refactor.

### Adding a new legacy analysis

1. Create `include/analysis/<family>/FooWorkflow.h` and `src/analysis/<family>/FooWorkflow.cpp`:
   a class deriving from `GenotypeData` with an `Options` struct and `run()`.
2. In `src/cli/LegacyOptions.cpp` add a `runFoo` lambda that fills the options
   from the parsed variables and runs
   `FooWorkflow workflow(std::move(*pter_gcta), options); workflow.run();`
   at the right position of the terminal `else if` chain.
3. Add `target_link_libraries(fooworkflow genotypedata ...)` in
   `CMakeLists.txt` and add `fooworkflow` to the `legacyoptions` link list.
4. Verify with a clean Release build, the full regression suite
   (`ctest --test-dir build/Release --output-on-failure`), the coverage run
   (`tests/run_coverage.sh build/Coverage`) and, before merging, the
   sanitizer run (`tests/run_sanitizer.sh build/Sanitizer`).

### Debugging

- Use `LOGGER.d(level, msg)` for debug messages (only visible in debug builds).
- `#ifndef NDEBUG` blocks in `include/analysis/grm/GRM.h` show test-only file handles.
- Build in Debug mode: `cmake -DCMAKE_BUILD_TYPE=Debug ...`.
- The `--verbose` flag shows peak memory usage on Linux.

## Style and test wiring

- `clang-format` with the root `.clang-format` is authoritative for C/C++ formatting; never hand-format around it. The `style.audit` ctest runs `tests/audit_style.py` and also enforces include order, `#pragma` rules and naming.
- The CMake test helpers (`gcta_add_unit_test`, `gcta_link_math`, `gcta_add_regression_test`) live in `tests/CMakeLists.txt`; add new unit tests through them instead of copying the executable/test boilerplate.

## Conventions

- **No comments** unless explicitly necessary (codebase style).
- **Error handling**: use `LOGGER.e(0, "message")` to log and exit; use
  `LOGGER.w(0, "message")` for warnings.
- **Memory**: use `posix_mem_free` for aligned allocations (see `GRM`
  destructor, `infra/aligned_memory.hpp`); use the `infra/memory_info.h`
  functions for memory tracking.
- **File I/O**: use the `Logger` for log output; use standard `FILE*` or
  `std::ofstream` for data output.
- **Naming**: classes are PascalCase (`Geno`, `GRM`, `FastFAM`); methods are
  snake_case or camelCase; static members prefixed with `s` or in static
  maps; member variables often prefixed with `b` (bool) or `n` (count).
- **Includes**: headers live under `include/{analysis,cli,data,infra}/`. Use
  qualified project includes such as `"data/individual/Geno.h"`, and `<Header>` for
  system/third-party headers. Group them in the order given in `docs/development/naming.md`.
- **Third-party headers**: PLINK2 pgen library at
  `third_party/plink-ng/2.0/include`; Eigen at `eigen-mirror/eigen#3.4.0`.
