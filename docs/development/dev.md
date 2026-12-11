# Development guide

See [Known issues](known_issues.md) for documented defects and preserved legacy quirks and [Naming conventions](naming.md) for the identifier, member, loop and file rules before changing analysis code.

## Source layout

Sources and headers use mirrored module directories, but not every source file has a same-named header:

```text
src/cli/                        include/cli/
src/data/individual/            include/data/individual/
src/data/individual/formats/    include/data/individual/formats/
src/data/summary/               include/data/summary/
src/analysis/<family>/          include/analysis/<family>/
src/linalg/                     include/linalg/
src/infra/                      include/infra/
```

The intentional file-level exceptions are:

- `GenotypeGRM.cpp`, `GenotypeMKL.cpp`, and `GenotypeSummary.cpp` implement `GenotypeData` members declared in `include/data/individual/GenotypeData.h`.
- `SharedLoader.cpp` implements the shared loader operations declared in `include/cli/SharedLoaderOptions.h`.
- `AssociationRunners.cpp`, `VarianceRunners.cpp`, `GeneticsRunners.cpp`, and `SummaryAndDataRunners.cpp` implement the per-domain typed runners declared in `include/cli/TypedRunners.h` and the family CLI headers.
- `MROptions.cpp` implements the option helpers declared in `include/analysis/mendelian_randomization/MRAnalysis.h`.
- `main.cpp` is the executable entry point and has no corresponding header.

Module groups (see Build rules for the target list):

- `cli` (`gcta_cli`): the root and family routers, CLI11 option registration and validation, typed command values, shared loaders, and typed runners.
- `data/individual` (`gcta_data`, plus the separate `geno`/`referencedata`/`genotypedata`/`genotypegrm`/`genotypemkl`/`genotypesummary` targets): individual-level phenotype, marker, genotype, covariate and relationship I/O processing, reference-genotype access, and the shared `GenotypeData` state used by workflows; `data/individual/formats` holds BGEN variant metadata, compressed payload, dosage decoding, and the PLINK/BGEN readers and writers.
- `data/summary` (`gcta_data`): summary-level association statistics and association summary output.
- `analysis/reml` (`gcta_analysis_reml`, workflows in `gcta_workflows`): the REML optimizer, report, sample layout and the univariate, bivariate and within-family workflows.
- `analysis/he` (`gcta_analysis_he`): HE regression on sparse relationships and vectorized pair products.
- `analysis/grm` (`gcta_analysis_grm`): GRM construction, manipulation and sparse GRM input.
- `analysis/mlma`, `analysis/fastgwa`, `analysis/cojo`, `analysis/fastbat` (`gcta_analysis_mlma`/`_fastgwa`/`_cojo`/`_fastbat`): the association analyses, including the saddlepoint approximation shared by fastGWA and fastBAT.
- `analysis/ld`, `analysis/pca`, `analysis/population` (`gcta_analysis_ld`/`_pca`/`_population`): LD scores and pruning, PC adjustment and projection, and Fst/PAA/IBC.
- `analysis/mendelian_randomization` (`gcta_analysis_mendelian_randomization`): GSMR and mtCOJO.
- `analysis/eqtl` (`gcta_analysis_eqtl`): expression input, ERM, and eCOJO.
- `analysis/simulation` (`gcta_analysis_simulation`): GWAS and trait simulation.
- `analysis/stat` (`gcta_stat`): shared statistical helpers (`stat_lib`, `distributions`, `linear_regression`, `liability_scale`).
- `infra` (`gcta_infra`): the spdlog-backed `Logger`, string/vector/file utilities (`string_utils`, `vector_utils`, `file_utils`), system and memory information, the numeric backend (`numeric_backend.h`, with the per-OS and per-backend implementations described under Platform-specific code), matrix inversion and the zlib stream wrapper.
- `linalg` (`gcta_linalg`, `gcta_linalg_cpu`, `gcta_linalg_cuda`): the backend-independent operator layer and runtime dispatcher plus the CPU backend (always linked) and the optional CUDA backend (`GCTA_ENABLE_CUDA=ON`, or loud-failure stub when `OFF`; see ADR 0002).

The PC-adjustment workflow still shares the legacy summary-statistics support, and the statistical helpers in `analysis/stat` and the string helpers in `infra/string_utils.h` have not been consolidated with the shared data modules; do not replace them merely for architectural symmetry.

## Typed command dispatch

`src/main.cpp` prints the version banner for every invocation but `--version`,
handles root help, and passes every other invocation to `cli::run_next`; the
`Analysis started` and `Hostname` lines are printed to the terminal when a
valid command opens its log (`cli::RuntimeScope`), never for help or a usage
error. The dispatch path is:

```text
main()
  -> cli::run_next                         (src/cli/NextCli.cpp)
  -> the family run_next_* router          (src/cli/*Runners.cpp)
  -> the family CLI11 parser               (src/cli/<Family>Cli.cpp)
  -> typed loading and analysis/workflow execution
```

Each family parser produces typed command values plus an explicit help, error,
or run result. Valid commands prepare the log, thread count and numeric backend,
then use the shared option and loader code in `NextOptions.cpp`,
`SharedLoader.cpp` and `CliRuntime.cpp` before calling the owning analysis or
workflow. The contract of every family (inputs, options, artifacts, exit
codes and test anchors) is in the [typed CLI family specifications](../adr/0003-typed-cli-family-specifications.md).
A new command or option must be wired through its family parser and
runner, with focused parser tests, the applicable regression or capability
ledger coverage, and an update of its section there.

There is no raw-flag parser, canonical legacy-flag translation, supported-v2
flag gate, or fallback dispatcher. Missing and unknown commands, retired raw
`--flag` invocations, and invalid typed options fail explicitly; root and family
help exit without opening a log.

Use `Pheno`, `Marker`, and `Geno` for the shared streaming genotype path.
`Geno::loop_double()` accepts extracted-marker indices, while marker-management
functions may use raw BIM indices; do not mix these index spaces. For ordinary
BED input, centered and standardized `GenoBufItem::geno_` values use
allele-frequency scaling, matching the legacy GSMR convention.

## Build rules

Module targets are architecture-owned: all sources of one module compile into one static library (`src/**/CMakeLists.txt`). The CLI, data, analysis, workflow and infrastructure modules are created through `gcta_add_module` (`cmake/GCTAModule.cmake`), which applies the common include directories, the shared external usage requirements (`Boost::algorithm`, `Boost::math`, `Eigen`, `gcta::math_abi`) and the warning policy. Dependencies used by a single module (`Boost::crc` and `sqlite3` in `gcta_data`, the PLINK2 reader headers in `geno`, `spdlog` in `gcta_infra`) are linked by that module's own file. The three linear-algebra targets (`gcta_linalg`, `gcta_linalg_cpu`, `gcta_linalg_cuda`) are declared explicitly in `src/linalg/CMakeLists.txt` to keep the frontend/backend composition separate. Intra-project dependencies are stated as explicit `target_link_libraries` calls in the module's own file, so the link graph stays greppable. Do not add new source files with globs or add further bypasses of the module helpers.

The module targets are:

| Target | Sources |
|---|---|
| `gcta_infra` | all of `src/infra` |
| `gcta_linalg`, `gcta_linalg_cpu`, `gcta_linalg_cuda` | the operator layer/dispatcher, CPU backend and optional CUDA backend (`src/linalg`) |
| `gcta_data` | `src/data/individual` formats and helpers, `Pheno`/`Marker`/`Covar`, `src/data/summary` |
| `gcta_stat` | `src/analysis/stat` |
| `gcta_workflows` | every `*Workflow.cpp` orchestration source |
| `gcta_cli` | all of `src/cli` |
| `gcta_analysis_<family>` | `src/analysis/<family>` minus workflow sources (reml, he, grm, mlma, fastgwa, cojo, fastbat, ld, pca, population, mendelian_randomization, eqtl, simulation) |

Six legacy per-source targets stay out of the folded modules because their upward or native edges would drag unrelated members into every consumer or would close a cycle: `genotypedata`, `genotypegrm`, `genotypemkl`, `genotypesummary`, `geno`, `referencedata`. `ReferenceData` constructs `Geno`, and `Geno` consumes `Pheno`/`Marker` from the data module; folding `ReferenceData` into `gcta_data` would therefore close a `gcta_data <-> geno` cycle, so `referencedata` is its own target sitting above both (`referencedata -> geno -> gcta_data`, nothing depends on it downward), keeping the declared module graph acyclic without relying on repeated static archives.

Analysis modules must not link `gcta_linalg_cpu`. They see only the operator/front-end layer (or no linalg target at all): `GRMBuilder.cpp` calls the backend-selection points declared in `linalg/Gemm.h`/`linalg/Syrk.h`, so `gcta_analysis_grm` records its frontend dependency with `gcta_linalg`. The backend archives are linked behind `gcta_linalg` (`gcta_linalg_cpu` always, `gcta_linalg_cuda` as the real CUDA backend or its `CudaStub.cpp`), and `src/linalg/BackendDispatch.cpp` chooses between `gcta_linalg::cpu::*` and `gcta_linalg::cuda::*` at run time from `ExecutionContext::backend` (ADR 0002). `gcta_cli` also names `gcta_linalg_cpu` last so the computed link line places the CPU backend archive after the analysis archives, keeping `GRMBuilder`'s GEMM/SYRK symbols resolved. The `gcta64` composition links the application root (`gcta_cli`, `gcta_infra`) plus the native surfaces (`Pgenlib`, `sqlite3`, `libzstd`, `Threads`, `zlib`, `dl`, `GSL`). Uniform `EIGEN_USE_MKL_ALL` + `EIGEN_MKL_NO_DIRECT_CALL` on `gcta::math_abi` keeps Eigen's `PartialPivLU` and other MKL-backed instantiations identical across translation units without needing a link-order pin on `gcta_analysis_fastgwa`. No analysis archive hard-codes a backend; the run-time choice stays in `BackendDispatch.cpp` with no silent fallback. `GCTA_GRM_SYRK` stays a PRIVATE definition of `gcta_analysis_grm` (`GRMBuilder.cpp` is its sole user).

Namespaced aliases (`gcta::infra`, `gcta::data`, `gcta::stat`, `gcta::linalg`, `gcta::backend_cpu`, `gcta::analysis_<family>`, `gcta::workflows`, `gcta::cli`) exist for consumers outside the source tree.

Project-owned libraries, `gcta64` and the test executables enable `-Wshadow` through `gcta_enable_project_warnings`; third-party dependencies stay exempt. Unit tests are registered with `gcta_add_unit_test` and regression scripts with `gcta_add_regression_test` in `tests/CMakeLists.txt`; never reorder `target_link_libraries` argument lists. Focused tests link module archives, and static archives pull only the members a test references, so a focused test does not build or link unrelated module code.

The Linux install rule sets `gcta64`'s install RPATH directly on the target. It contains `$ORIGIN/../lib` and external link directories, including the configured MKL path. `cmake/GCTAInstall.cmake` installs the runtime only: the `gcta64` executable plus the existing platform runtime libraries and resources. No static archives are installed (`dcdflib` and the module targets stay build-only), so every platform's `install(TARGETS)` names `RUNTIME` only, which cannot pull an archive. Linux and macOS still create an empty `lib` directory (`install(DIRECTORY DESTINATION lib)`) because `scripts/hpc/build.sh` copies MKL runtime libraries into the installed `usr/lib` and `scripts/mac/build.sh` passes the installed `lib` to dylibbundler; `tests/install_smoke.cmake` fails `install.runtime` if any `*.a`/`*.lib` shows up under the installed `lib`.

## Platform-specific code

Two independent axes select the platform implementations, and the shared code
carries no conditional compilation over either: the operating system
(`linux`, `windows`, `macos`) and the math-library backend (`mkl`,
`accelerate`). The CPU architecture (x86 or arm64) is a fact of the build,
not a selection axis; only the OpenBLAS runtime override below depends on
it.

`cmake/GCTAPlatform.cmake` resolves both before any target exists:

- `GCTA_OS` comes from CMake's own variables.
- `GCTA_BLAS_BACKEND` is the cache entry that selects the backend, `mkl` or
  `accelerate`; empty selects the platform default (`mkl` on Linux and
  Windows, `accelerate` on macOS). It is a build-time choice and unrelated to
  `GCTA_NUMERIC_BACKEND`, the environment variable whose `openblas` value
  rebinds the GRM BLAS at run time; `openblas` is a runtime override only,
  never a build backend.
- The same file is the single place that knows which OS x backend pairs are
  valid: `GCTA_COMBINATIONS` lists them, and the combination table holds one
  row per pair stating what it compiles, links and includes: the Eigen
  definitions and the library carried by `gcta::math_abi`, the backend's
  include directories, the numeric-backend binding, the folded-operator
  variant and the OpenBLAS runtime override. The supported pairs are
  `linux+mkl`, `windows+mkl` and `macos+accelerate`; any other pair, or an
  unknown backend name, fails at configure time with `message(FATAL_ERROR)`
  instead of falling back.

Where a piece of code lives follows from what makes it necessary:

| Depends on | Lives in | Selected by |
|---|---|---|
| the operating system only | `src/infra/os/<os>/` | `GCTA_OS` |
| the math library only | `src/infra/backends/<backend>/`, with private headers in `include/infra/backends/<backend>/` | the backend of the pair |
| both | the backend directory, with an entry in the combination table | the pair's row |
| neither | the shared code of `src/infra`, `include/infra`, `src/linalg` and `include/linalg` | nothing |

The rules that keep it that way:

- Shared code carries no operating-system, architecture or math-library
  `#if`. `style.audit` (`tests/audit_style.py`) fails on the OS macros, on
  the raw architecture macros (`__x86_64__`, `__aarch64__` and the other
  compiler spellings), on `GCTA_CPU_x86` and on any `GCTA_ARCH_*` macro in
  the shared code of `src/infra`, `include/infra`, `src/linalg` and
  `include/linalg`, that is, outside the axis directories. It does not scan
  the rest of the tree, where `Geno.cpp` and `GRM.cpp` still gate x86
  `popcnt` intrinsics on `GCTA_CPU_x86`. `include/infra/architecture.h` is
  the one shared header allowed to test the raw architecture macros: it
  derives `GCTA_ARCH_*` and `GCTA_CPU_x86` from them for those callers, and
  `numeric_backend.h` keeps including that header for them.
- Every interface has one implementation in each OS directory and one per
  backend. `gcta_axis_sources` resolves the selected files and fails at
  configure time when one is missing, so a gap surfaces before link time on a
  platform nobody can test.
- A shared header never chooses a backend through include-directory ordering.
  `include/infra/numeric_backend.h` includes the generated
  `infra/backend_selection.h`, which forwards to the selected backend's
  private header. The generated directory is part of `COMMON_INCLUDES`, so
  every target that can include `infra/numeric_backend.h` can include it.
- Build logic that depends on the OS alone (OpenMP flags, zlib, GSL, the
  install rules) stays keyed on the OS where it lives; a math-library
  decision never reads an OS test.

What sits behind the interfaces:

- `include/infra/numeric_backend.h`: `numeric_backend::dsyrk`, `dgemm` and
  `initialize`, plus the declarations of the selected backend: its BLAS/LAPACK
  headers, the index type `numeric_backend::BlasIndex` (everything is LP64)
  and backend-neutral wrappers (`potrf`, `potri`, `getrf`, `getri`, `geqrf`,
  `ormqr`, `gemv`, `gemm_call`, `syrk_call`) over the library's BLAS/LAPACK
  names, so legacy callers under `src/analysis` never dispatch math symbols by
  `GCTA_CPU_x86`.
- `include/infra/symmetric_eigen.h`: `infra::symmetric_eigen`, the full
  eigendecomposition of a dense symmetric matrix. The MKL pairs keep Eigen's
  `SelfAdjointEigenSolver`, whose `LAPACKE_dsyev` path preserves the pinned
  reference's numerics; `macos+accelerate` calls Accelerate's `dsyevd`
  directly, because Accelerate exports no `LAPACKE_*` entry point and its
  divide-and-conquer routine is about five times faster than Eigen's solver.
- The OpenBLAS runtime override (`GCTA_NUMERIC_BACKEND=openblas`: the CPUID
  vendor check and the `dlopen` of libopenblaso) is the one piece that needs
  both axes. It lives in `src/infra/backends/openblas/runtime_loader.cpp`, is
  compiled only for Linux + MKL on x86, contains no `#if`, and is reached from
  `numeric_backend::initialize()` through a hook that
  `backends/openblas/no_override.cpp` leaves empty in every other build. The
  hook is declared in `backends/openblas/runtime_override.h`, which the
  caller and both definitions include.
- `include/infra/memory_info.h`, `system_info.h`, `aligned_memory.h`,
  `environment.h`, `terminal.h` and the `infra::` helpers of `file_utils.h`
  (`path_separator`, `end_position`): one interface and one implementation per
  OS under `src/infra/os/<os>/`. On macOS `getrusage` supplies the peak
  resident size and the other memory counters read as unavailable; the command
  layer asks which counters are readable (`cli::RuntimeScope`) and reports a
  missing peak virtual size in the verbose memory report instead of warning,
  so no platform check appears above infra.
- `src/linalg/backends/cpu/`: the CPU kernels. `HostFoldedBlas.cpp` and
  `HostFoldedEigen.cpp` differ in what provides the folded operator's panel
  products, the BLAS or Eigen's own expressions. `macos+accelerate` keeps the
  BLAS panels (K23: before the row defined `EIGEN_USE_BLAS`, Eigen's own GEMM
  split the k sum differently in every OpenMP context); the MKL pairs keep
  Eigen. `HostFolded.h` is the shared private
  interface, and the public `SymmetricOperator::apply` interface is unchanged.

New platform implementations belong in a new file of the axis directory they
depend on, selected by the owning `CMakeLists.txt` or by a row of the
combination table, not in CLI, workflow, analysis, data or the backend-neutral
operator layer. Legacy direct BLAS/LAPACK and OpenMP calls in analysis and data
are the documented exception until their Operator is ported (ADR 0001); do not
add new ones. Splitting such a legacy parallel loop into mutually exclusive
specialized paths, one of which runs per call, keeps that exception; making
serial work parallel does not.

Tests express platform differences without adding platform code to the library:
per-platform baselines under `tests/baselines/<sys.platform>/` (see `baseline_path` in
`tests/regression/gcta_runner.py`) and narrowly scoped platform assertions in the
affected unit tests. A test run pins its BLAS thread count with `MKL_NUM_THREADS`
and with `VECLIB_MAXIMUM_THREADS`, the only thread control Accelerate reads.

## Regression requirements

Run tests after each change:

```sh
cmake --preset release
cmake --build build/Release -j 4
ctest --test-dir build/Release --output-on-failure -j 4
```

`cmake --preset release|coverage|sanitizer` configures `build/Release`, `build/Coverage` and `build/Sanitizer` respectively, taking `MKL_DIR`, `GCTA_LEGACY_REFERENCE` and `GCTA_REQUIRE_REFERENCE` from the environment. `GCTA_REQUIRE_REFERENCE=ON` turns a missing or nonexistent reference binary into a configure error instead of a typed-only run, and the optional `GCTA_REFERENCE_SHA256` cache entry verifies the reference binary's checksum in `tests/CMakeLists.txt`. `tests/run_coverage.sh` and `tests/run_sanitizer.sh` configure their default build directories through the same `coverage` and `sanitizer` presets, so script-driven and manual configurations cannot drift; a positional BUILD directory argument still configures explicitly.

For a clean validation build, configure a separate Release directory and run the same tests plus `install.runtime`. The full gate additionally consists of:

- `tests/run_coverage.sh`: the complete suite under gcov instrumentation; fails below 90% total line coverage, below 90% line coverage in any source file, or below 70% branch coverage (compiler-generated exception edges excluded).
- `tests/run_sanitizer.sh`: the integration tests and every unit test except `analysis.cojo` and `infra.memory_info` under AddressSanitizer and UndefinedBehaviorSanitizer, plus the LeakSanitizer drivers over the non-PGEN scenarios.
- Reference-aware regression tests: current typed commands against the pinned reference binary, configured with `GCTA_LEGACY_REFERENCE`; covered artifacts must match byte-for-byte without normalization.
- `style.audit`: `clang-format`, `ruff`, include-group order, `#pragma` rules, the naming rules in `docs/development/naming.md` and the platform-macro rule of the previous section.

### Differential reference binary

The reference binary is built from commit `2357c4a` (Release, Linux x86-64, GCC 16.2) and lives outside the repository in a persistent cache, not in `/tmp`, which is a tmpfs that is wiped on reboot:

```text
/home/kai/.cache/gcta-reference-2357c4a/gcta64
```

A rebuild is not bit-identical because the binary embeds its build timestamp, so a fixed checksum cannot identify it; compare it through the differential suite instead, or pass a local copy's SHA256 through `GCTA_REFERENCE_SHA256` when a specific artifact must be verified. To rebuild it, check out `2357c4a` in a separate worktree, configure with `-DGCTA_BUILD_TESTING=OFF`, build the `gcta64` target and confirm that the differential suite passes. Do not replace it with a binary from any other commit.

The reference must resolve the host `libz` at run time: the commit `2357c4a` build bundles the CPM-fetched zlib through its RUNPATH, whose deflate output differs from the host library's, so a rebuilt reference has to be compared with the differential suite while its `_deps/zlib-build` directory is absent (or stripped from its RUNPATH). The current build links the host `libz` on Unix for the same reason.

When changing a workflow or its typed command:

1. Add regression tests against the existing implementation first. Use independent numerical oracles where practical; exit-code-only tests are insufficient for statistical code.
2. Cover primary outputs, errors, exit status, input subsets, and 1/4-thread agreement. Every source file must stay above the per-file coverage floor, so cover the error and edge paths of new code as well.
3. Preserve formulas and output formats during an orchestration change, and use the pinned reference or independent oracles to compare the results.
4. Confirm that tests exercise the intended typed command and implementation rather than another family router or a test-only substitute.
5. Remove obsolete implementations in a separate commit only after compatibility is established. Do not rewrite baselines to hide differences.

Deterministic binary outputs should match byte-for-byte. Text results should be compared at their written precision, with documented handling for known nondeterministic fields.

Correctness tests are independent and parallel: each test writes only to its own work directory (`tests/output/<test name>` under the build directory) and never to a shared path, so the gates run `ctest -j8`. Performance measurements (`tests/benchmark`) must never run in parallel with other work. Passed tests have their outputs removed at the end of a gate (`tests/clean_test_output.py`, also available as the `test-output-clean` target); failed tests keep theirs.

## Deferred known issues

The general list of open defects and preserved legacy quirks is in [Known issues](known_issues.md). The item below is kept with its full reproduction recipe because it needs a decision about third-party code.

### PgenReader 64-byte leak

Deferred by the user on 2026-11-18; do not suppress the leak report or patch `third_party/` without permission.

LeakSanitizer reports a 64-byte allocation from `third_party/Pgenlib/PgenReader.cpp:131` in `PgenReader::Load()`. The allocation is held by the local `pgfi_alloc` pointer, while `PgenReader::Close()` has no access to that pointer and cannot release it safely through the existing public interface. Resolving the issue requires permission to patch or update the third-party reader, or approval to redesign the first-party genotype reader.

To reproduce in the configured Linux sanitizer environment:

```sh
cmake --build build/Sanitizer --target gcta64
env LD_PRELOAD="$(gcc -print-file-name=libasan.so.8)" \
    ASAN_OPTIONS='detect_leaks=1:halt_on_error=1' \
    build/Sanitizer/gcta64 \
    data freq \
    --bfile tests/data/gcta_legacy/toy \
    --out /tmp/opencode/gcta-pgenreader-leak \
    --threads 1
```

The analysis itself completes, after which LeakSanitizer reports `64 byte(s) leaked in 1 allocation(s)` with `PgenReader::Load()` in the allocation stack.
