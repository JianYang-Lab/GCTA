# Development guide

See [Build GCTA](../build.md) for prerequisites and build/test commands,
[Known issues](known_issues.md) for open defects and preserved quirks, and
[Naming conventions](naming.md) for identifier, member, loop and file rules.

## Task map

Identify the owning layer and read its callers before editing:

| Task | Primary locations to inspect |
|---|---|
| Typed command or option | `src/main.cpp`, `src/cli/NextCli.cpp`, the family `src/cli/*Cli.cpp` and `src/cli/*Runners.cpp` files, `src/cli/CliRuntime.cpp`, and the command's tests and `tests/cli_capability_ledger.json` |
| Analysis or workflow | The matching `src/analysis/<family>/` sources, including workflow sources compiled into the `gcta_workflows` target, and numerical or regression tests |
| Genotype or summary data | `src/data/individual/`, `src/data/summary/`, the matching format readers, and differential tests |
| Linear algebra | `src/linalg/`, its backend boundary, and numerical or thread-agreement tests |
| Build or packaging | `src/CMakeLists.txt`, `cmake/GCTA*.cmake`, and the owning `src/**/CMakeLists.txt` |
| Infrastructure | `src/infra/` and focused unit tests |

Paths in this table are relative to the repository root. Check documentation
against current source and tests and report any conflict instead of silently
choosing between them.

## Source layout

Sources and headers use mirrored module directories:

```text
src/cli/                        include/cli/
src/data/individual/            include/data/individual/
src/data/individual/formats/    include/data/individual/formats/
src/data/summary/               include/data/summary/
src/analysis/<family>/          include/analysis/<family>/
src/linalg/                     include/linalg/
src/infra/                      include/infra/
```

Most sources have a matching header; some legacy files complete a class or
interface declared elsewhere, and `main.cpp` has none. The per-directory
[src/CMakeLists.txt](../../src/CMakeLists.txt) files own the target graph: `cli`
commands, `data` data and format handling, `analysis/<family>` methods, `infra`
platform/numeric code, and `linalg` operators/backends.

`linalg/` is the standalone CMake project of `gcta::linalg`: it builds the
operator library with one math backend and none of the other modules, and
installs it as a package for other projects ([The `gcta_linalg`
package](../build.md#the-gcta_linalg-package)).

Workflow orchestration lives in `gcta_workflows` even under `analysis/<family>`:
the univariate, bivariate and SNP-BLUP REML workflows are there, while
`WithinFamilyREML` remains in `gcta_analysis_reml`. PC adjustment uses the shared
`data/summary` readers; COJO, fastBAT and mBAT still use
`GenotypeData::init_summary_statistics`
(`src/data/individual/GenotypeSummary.cpp`). Population includes genetic
distance and `hapmap-distance`.

## Typed command dispatch

`src/main.cpp` prints the version banner except for `--version`/`-V`, handles
root help (`--help`/`-h` at `argv[1]`), and passes the rest to `cli::run_next`.
When `argv[1]` starts with `--` and is neither `--help`, `--version` or
`--config` nor prefixed with `--config=`, `cli::run_next` translates the raw
flags to a typed argv with `translate_raw_argv`
(`src/cli/RawTranslator.cpp`) and re-enters `run_next`. `Analysis started`
and `Hostname` appear only when a valid command
opens its log (`cli::RuntimeScope`), never for help or usage errors.

```text
main()
  -> cli::run_next                 (src/cli/NextCli.cpp)
       (raw argv[1] --flag: translate_raw_argv -> run_next)
  -> family run_next_* router      (src/cli/*Runners.cpp)
  -> family CLI11 parser           (src/cli/<Family>Cli.cpp)
  -> typed loading and analysis/workflow execution
```

Each parser returns typed values plus help, error or run. Valid commands prepare
the log, threads and backend, use the shared option/loader code, then call the
owning analysis or workflow; family contracts are in [ADR 0003](../adr/0003-typed-cli-family-specifications.md).
New commands and options need parser/runner wiring, focused tests and ledger
coverage. There is no separate raw-flag parser or v2 gate/fallback: translated
raw calls run through the same typed parsers and runners as typed subcommands.
Root `--help` (and `-h`) exits 0 without a log and lists the typed commands plus
a single `Raw flags:` section generated from `raw_flags()` in `RawTranslator`,
which remains the authority for the full raw set. Root help is not a raw-flag
help: `--help` anywhere else in a raw flag list fails as an unknown raw option,
and unknown or obsolete raw flags and other raw translation errors exit 2
without opening a log. Missing commands, unknown
command words and unknown typed options likewise exit 2 without a log.

Use `Pheno`, `Marker` and `Geno` for streaming genotypes. `Geno::loop_double()`
takes extracted-marker indices while marker management may use raw BIM indices;
do not mix them. Centered/standardized BED `GenoBufItem::geno_` values use
allele-frequency scaling, matching the legacy GSMR convention.

## Build rules

Module targets are architecture-owned. Each `src/**/CMakeLists.txt` lists its
sources and intra-project links explicitly; `gcta_add_module`
([cmake/GCTAModule.cmake](../../cmake/GCTAModule.cmake)) applies common includes,
external requirements (`Boost`, `Eigen`, `gcta::math_abi`, `OpenMP`) and
warnings. No globs or bypasses; a single-module dependency is linked in that
module's file. `gcta_linalg_cpu` and the real `gcta_linalg_cuda` target link
`OpenMP::OpenMP_CXX` themselves; `build.openmp.audit` fails when a compiled
project translation unit contains `#pragma omp` without `-fopenmp`.

The six legacy per-source targets `genotypedata`, `genotypegrm`, `genotypemkl`,
`genotypesummary`, `geno` and `referencedata` stay outside `gcta_data`: their
upward/native edges would pull unrelated members into every consumer or close a
cycle (`ReferenceData` constructs `Geno`, which consumes `Pheno`/`Marker` from
`gcta_data`). They are the only preserved per-source exceptions; see
[src/data/CMakeLists.txt](../../src/data/CMakeLists.txt).

Analysis code depends on `gcta_linalg`, not the backend archives:
`gcta_linalg_cpu` and the optional GPU backend archives (`gcta_linalg_cuda`,
`gcta_linalg_metal`) sit behind the frontend, and
`src/linalg/BackendDispatch.cpp` selects from `ExecutionContext::backend`
(ADR 0002). `gcta_cli` lists `gcta_linalg_cpu` last among project dependencies so
the CPU archive follows the analysis archives and GRMBuilder's GEMM/SYRK symbols
resolve. Do not add backend branches to analysis; its direct BLAS/LAPACK calls
are the legacy exception below.

Every target that can instantiate an Eigen kernel links `gcta::math_abi`; the MKL
pairs define `EIGEN_USE_MKL_ALL` and `EIGEN_MKL_NO_DIRECT_CALL` together, while
Accelerate defines `EIGEN_USE_BLAS`. The scope is set in
[cmake/GCTAPlatform.cmake](../../cmake/GCTAPlatform.cmake); do not add per-target
Eigen backend definitions.

Project libraries, `gcta` and tests enable `-Wshadow` through
`gcta_enable_project_warnings`; third-party code stays exempt. Tests and
regression scripts register with `gcta_add_unit_test`/`gcta_add_regression_test`
in [tests/cmake](../../tests/cmake). A focused test links the archives it needs;
each archive is compiled in full while static linking pulls only referenced
members. Never reorder `target_link_libraries` argument lists.

## Platform-specific code

Two axes select implementations: the OS (`linux`, `windows`, `macos`) and the
math backend (`mkl`, `accelerate`). The CPU architecture is a build fact, not an
OS/math axis: CPU ISA kernels live in `src/infra/arch/` and select their target
instructions per compile slice through `architecture.h`, while the OpenBLAS
runtime override also depends on the target CPU.

[cmake/GCTAPlatform.cmake](../../cmake/GCTAPlatform.cmake) resolves both before
the project module/source targets (dependency targets already exist) and owns
`GCTA_BLAS_BACKEND` (empty = platform default), the supported
`GCTA_COMBINATIONS` pairs, and configure-time failure for unsupported pairs.
`openblas` is not a build backend; it is the runtime override
`GCTA_NUMERIC_BACKEND=openblas`.

OS-only code lives in `src/infra/os/<os>/` (the host processor name comes from
`get_cpu_name()` there for the CLI's `Compute device:` line, never from linalg),
and backend-only code in `src/infra/backends/<backend>/` with private headers in
`include/infra/backends/<backend>/`, code needing both is selected by its
combination-table row, and shared code stays under `src/infra`, `include/infra`,
`src/linalg` and `include/linalg`. GSL is required on Linux.

- Shared infra/linalg code carries no OS/architecture/math `#if`: `style.audit`
  ([tests/audit_style.py](../../tests/audit_style.py)) enforces the OS/math rule in
  those trees outside axis directories. CPU architecture, SIMD and ISA feature
  detection lives only in `include/infra/architecture.h` (`GCTA_ARCH_*`,
  `GCTA_CPU_*`, `GCTA_SIMD_*`, `GCTA_ISA_*`, all 0/1 macros). ISA-specific
  implementations live only in the flat `src/infra/arch/*.cpp` kernels that are
  listed literally (`arch/<name>.cpp`, no variables, globs or subdirectories) in
  `gcta_axis_sources(gcta_arch_sources "${CMAKE_CURRENT_SOURCE_DIR}" ...)` and
  compiled into `gcta_infra` once through `${gcta_arch_sources}` in
  `src/infra/CMakeLists.txt`. `style.audit` verifies that CMake list, checks the
  files on disk against it (an unlisted `.cpp` on disk is both reported and audited
  without ISA permission), and rejects other CMake files compiling `arch/*.cpp`.
  Only those CMake-listed `.cpp` files may use `GCTA_*` feature macros and SIMD/ISA
  constructs, and even they may not test raw compiler target macros or OS/math
  macros. Headers never get ISA permission (including headers in `src/infra/arch/`).
  Textually `#include`ing any `.cpp` file is rejected everywhere so a kernel cannot
  be pulled into another translation unit.

  The architecture/SIMD audit scans `src/` and `include/` over its own
  `ARCH_AUDIT_SUFFIXES` set (`.c`, `.cc`, `.cpp`, `.cxx`, `.c++`, `.m`, `.mm`, `.cu`,
  `.cuh`, `.h`, `.hh`, `.hpp`, `.hxx`, `.h++`, `.inc`, `.inl`, `.ipp`, `.tpp`), with
  no per-file exclusions; `CXX_SUFFIXES` for clang-format/naming/include checks is
  unchanged. It rejects outside `architecture.h`:
  - raw compiler target macros on preprocessor lines, and also on ordinary code
    lines (`int x = __FMA__;`): fixed CPU-family/endianness names plus macro
    families `__AVX*__`, `__AMX*__`, `__SSE*`/`__SSSE*`/`__MMX*__`, `__FMA*__`,
    `__BMI*__`, `__POPCNT*__`, `__LZCNT*__`, `__PCLMUL*__`, `__AES*__`, `__SHA*__`,
    other listed x86 feature families, `__ARM_NEON*`, `__ARM_FEATURE_*`,
    `__ARM_ARCH*`, `__ARM_FP*`, `__AARCH64*` and `__ORDER_*_ENDIAN__`;
  - `GCTA_{ARCH,CPU,SIMD,ISA}_*` macros on preprocessor directive lines (`#if`,
    `#ifdef`, `#ifndef`, `#elif`, `#define`, `#undef`), which is where macro
    conditions and aliases live. Ordinary C++ identifiers such as a local
    variable named `GCTA_CPU_count` are not flagged for their spelling alone;
  - SIMD/intrinsic headers (`arm_neon.h`, `arm_sve.h`, `arm_sme.h`, `intrin.h`,
    `*intrin.h` such as `x86intrin.h`/`immintrin.h`, `mm_malloc.h`, quoted or
    angle-bracket, matched on comment-stripped lines so trailing `/* ... */` or
    `//` comments cannot bypass the match);
  - SIMD vector/scalar types (NEON `int*`/`uint*`/`float*`/`bfloat*`/`poly*` vector
    and poly types, `__m64`/`__m128`/`__m256`/`__m512*` and `__mmask*`), intrinsic
    calls (NEON lane-type-suffixed `v*_<lane>` family — checked to match every
    `v*_*` intrinsic in Clang's `<arm_neon.h>` — plus `v..._p128`/`_bf16`/`_mf8`,
    `_mm*`, `_tzcnt_*`/`_lzcnt_*`/`_popcnt`/`__popcnt*`/BMI `<intrin.h>` intrinsics,
    `_BitScan*`, `_pdep`/`_pext`, and `__builtin_ia32_*`/`__builtin_neon_*`/
    `__builtin_arm_*`), `__attribute__((target(...)))`/`target_clones` (and
    `[[gnu::target...]]`, bare `target_clones` tokens outside `__has_attribute`
    normalization in `architecture.h`), `#pragma target` / `#pragma GCC target` /
    `#pragma clang attribute` / `#pragma intel target`, and `vector_size` /
    `__vector_size__` attributes (an ordinary `vector_size()` method, `target()`
    function or `vget()`/`vadd()` call is not flagged). Portable compiler builtins
    such as `__builtin_popcountll`, `__builtin_ctzll` and `__builtin_bitreverse64`
    and ordinary compiler auto-vectorization stay allowed.

  `architecture.h` itself is the only place raw target macros may be tested via
  `defined(...)` (bare raw target macros are rejected there too; `__linux__`,
  `_WIN64` and `_MSC_VER` are allowed inside `defined()` for ISA guards; endian
  comparison and `GCTA_*` composition are allowed), and may not use SIMD/ISA
  constructs. OS/math macros keep their documented axis-directory and
  analysis/data scope (still banned in `src/infra/arch/*.cpp`). Callers use
  macro-free `.h` interfaces (`bit_ops.h`, `popcount.h`, `bed_decode.h`,
  `mask_counts.h`, `geno_word_counts.h`); `bit_ops.hpp` and `popcount.hpp` remain
  as pure compatibility forwarding headers that only `#include` their `.h`.
  Per-slice `architecture.h` selection preserves per-target NEON/SWAR/PMULL and
  Linux x86 `target_clones`/`target` multiversioning in cross-compiled and
  universal (`CMAKE_OSX_ARCHITECTURES`) builds alike. `style.audit` runs planted
  positive and negative self-tests on every invocation with exact `(file, line)`
  matching (`python3 tests/audit_style.py --self-test` runs just those).

  Remaining static-audit boundaries: the audit is token/regex-based over
  `strip_cpp`/`strip_comments` output, not a full C++ preprocessor and parser.
  Object-like `GCTA_*` macro expansion inside arbitrary runtime C++ expressions
  (versus preprocessor directives) is not distinguished from a same-named local
  variable; macro token pasting and backslash-spliced `#include`/macro names are
  not reconstructed; a brand-new vendor intrinsic outside the header/type/call/
  attribute families above with no target macro or intrinsic header could evade
  name matching; and target-gated branches for other architectures are audited
  textually, not compiled, unless cross-built (see
  [Known issues](known_issues.md)).
- `gcta_axis_sources` fails at configure time when a selected implementation is
  missing. `include/infra/numeric_backend.h` reaches the selected backend via the
  generated `infra/backend_selection.h`, never include-directory ordering; the
  generated directory is in `COMMON_INCLUDES`.
- OS-only build logic (OpenMP discovery and flags, zlib, GSL, install) stays
  keyed on the OS; outside the combination table, a math decision does not read
  an OS test.

Canonical interfaces and selected files:
[include/infra/numeric_backend.h](../../include/infra/numeric_backend.h),
[include/infra/symmetric_eigen.h](../../include/infra/symmetric_eigen.h),
[src/infra/CMakeLists.txt](../../src/infra/CMakeLists.txt) and
[src/linalg/CMakeLists.txt](../../src/linalg/CMakeLists.txt); OpenBLAS lives in
`src/infra/backends/openblas/`, and the Eigen fallback that `linalg/` selects
with `GCTA_LINALG_MATH_BACKEND=eigen` in `src/infra/backends/eigen/` and
`include/infra/backends/eigen/`. The folded operator uses `HostFoldedBlas.cpp` on
`macos+accelerate` and `HostFoldedEigen.cpp` on MKL pairs; K23 in
[Known issues](known_issues.md#k23) records why.

New OS/backend implementations belong in the axis directory, selected by CMake
or the combination table, and new CPU ISA kernels in `src/infra/arch/*.cpp`
behind macro-free `include/infra/` interfaces — never in CLI/workflow/analysis/data,
public headers or the operator layer.
Legacy direct BLAS/LAPACK/OpenMP calls in analysis and data remain the documented
exception until ported (ADR 0001); new direct calls belong in a Backend and new
OpenMP in an Operator/Backend. Splitting a legacy loop into mutually exclusive
specialized paths keeps the exception; making serial work parallel does not.

### Platform differences in tests

`tests/baselines/<sys.platform>/` are optional overrides that fall back to
shared baselines (`baseline_path` in `tests/regression/gcta_runner.py`),
affected unit tests use narrow assertions, and tests pin BLAS threads with
`MKL_NUM_THREADS` and `VECLIB_MAXIMUM_THREADS`.

Platform-specific sources live in `tests/platform/<os>/` (C++ shims, per-OS
unit tests and Python drivers), the unit tests of one backend, the math
library (mkl, accelerate) or a device (cuda, metal), in
`tests/backend/<backend>/`, and shared tests stay in `tests/` and
`tests/regression/`.

The `PLATFORM` argument of `gcta_add_unit_test` decides where CMake builds and
registers the test: `shared` (the default) everywhere, `unix` on Linux and
macOS, and `linux`, `macos` or `windows` on that system only. A test that does
not apply to the configured OS leaves no target and no CTest entry, so a
POSIX-only test needs no platform `#if`. `gcta_add_regression_test` takes
`PLATFORM` as a label only: its Python drivers decide at run time what the host
can run.

The `BACKEND` argument of `gcta_add_unit_test` builds the test only when that
backend is compiled into the configuration (`GCTA_MATH_BACKEND`,
`GCTA_ENABLE_CUDA`, `GCTA_ENABLE_METAL`), defaults its source to
`tests/backend/<backend>/<target>.cpp`, and carries the labels `backend` and
`backend-<backend>`.

No C/C++ test source carries a preprocessor conditional: CMake selects the
tests, and `style.audit` rejects `#if`, `#ifdef`, `#ifndef` and `#elif` in test
files with the audited C/C++ suffixes (`.c`, `.cc`, `.cpp`, `.h`, `.hpp`) under
`tests/` (other suffixes such as `.mm` are not scanned by this check).

CTest labels describe what an entry covers. `platform-shared` marks a shared
test entry that may still contain narrow platform assertions; `platform-unix`,
`platform-linux` and `platform-macos` mark entries, or the mixed parts of an
entry, that only apply there. `backend` marks every numerical-backend test,
`backend-*` identifies its specific math-library or device backend, and `gpu`,
`reference` and `baseline` are orthogonal dimensions. The existing `unit` and
`integration` labels keep their meaning.

## Regression requirements

Use the [build guide](../build.md) for commands; a change is ready when the
Release suite and applicable gates pass:

- **Coverage** (`tests/run_coverage.sh`): full suite, failing below 90% total
  lines, 90% per-file lines, or 70% total branches. Linux uses gcov/gcovr, macOS
  llvm-cov (metrics differ); gcov excludes generated exception edges. The
  per-file floor has the documented `ReferenceData.h` artifact exemption in
  `tests/audit_coverage.py`. Default 8 jobs.
- **Sanitizers** (`tests/run_sanitizer.sh`): integration tests and all unit tests
  except `analysis.cojo`, `infra.memory_info.linux` and `infra.memory_info.macos`
  under ASan/UBSan. Leak checking (LeakSanitizer on Linux, the macOS `leaks` tool on
  an unsanitized build on Apple Clang) drives exactly LD, ACAT, BED GRM and BED
  univariate REML; fastGWA is excluded because every BED fastGWA run reports
  [K14](known_issues.md#k14-pgenreader-64-byte-leak), and the macOS tool excludes
  only the OpenMP runtime's own
  [K48](known_issues.md#k48-libomp-registration-retry-leak). Default 4 jobs.
- **Reference differentials**: typed commands against `GCTA_LEGACY_REFERENCE`
  must match covered artifacts byte-for-byte. Linux-only; macOS runs typed-only.
  `GCTA_REQUIRE_REFERENCE=ON` errors on a missing reference and
  `GCTA_REFERENCE_SHA256` verifies the reference binary.
- **Style** (`style.audit`): formatting, include order, pragmas, the naming subset
  in `tests/audit_style.py`, the platform-macro rule and the ban on
  preprocessor conditionals in tests; registers only with clang-format and
  ruff on `PATH`.

For workflow/typed-command changes: add regression tests first with independent
oracles; cover outputs, errors, exit codes, input subsets and 1/4-thread
agreement; preserve formulas/formats; confirm the intended command is exercised;
remove obsolete code only after compatibility, and never rewrite baselines to
hide differences.

Deterministic binaries match byte-for-byte; text compares at written precision
with documented nondeterministic fields. Correctness tests are independent, each
with its own work directory, and run at each gate's configured parallelism;
benchmarks never run alongside other work.

### Differential reference binary

The reference is built from `2357c4a` (Release, Linux x86-64, GCC 16.2). On the
original Linux development host it is cached outside the repo as the executable
in `/home/kai/.cache/gcta-reference-2357c4a/`; other hosts should point
`GCTA_LEGACY_REFERENCE` to a persistent local rebuild, not a file under `/tmp`.

A rebuild is not bit-identical because it embeds its build timestamp; compare it
through the differential suite or verify a specific reference binary with
`GCTA_REFERENCE_SHA256`. Rebuild by checking out `2357c4a` in a separate
worktree, configuring with `-DGCTA_BUILD_TESTING=OFF`, building the executable and
confirming the differential suite. Do not replace it with another commit's
binary.

The reference must resolve the host `libz`: the `2357c4a` RUNPATH points at the
CPM-fetched zlib, whose deflate output differs, so compare a rebuild while
`_deps/zlib-build` is absent or stripped from RUNPATH. The current build links
host `libz` on Unix for the same reason.
