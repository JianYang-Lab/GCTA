# Build GCTA

## Requirements

Prerequisites:

- CMake 3.16 or later for a manual configure; CMake 3.21 or later for `cmake --preset` (`CMakePresets.json` declares `cmakeMinimumRequired` 3.21).
- Ninja.
- A C++17 compiler: GCC later than 7.0, or Clang later than 8.0 (`cmake/GCTAOptions.cmake` rejects anything else with `VERSION_GREATER`).
- Intel MKL on Linux and Windows (`cmake/GCTAPlatform.cmake` calls `find_package(MKL REQUIRED)` on both).
- GSL on Linux (`cmake/GCTADependencies.cmake` calls `find_package(GSL REQUIRED)` on Linux; macOS and Windows use C99 `tgamma`).
- Python 3.10 or later when the tests are built (the default; `find_package(Python3 REQUIRED COMPONENTS Interpreter)` runs when `GCTA_BUILD_TESTING` is on; the style audit and the regression drivers use syntax that older interpreters reject).

Initialize the plink-ng submodule before configuring:

```sh
git submodule update --init
```

CPM fetches the remaining pinned dependencies listed in `cmake/GCTADependencies.cmake`. On Linux and macOS the executable links the system `libz` because gzip artifacts must stay byte-identical to the differential reference. Linux always requires Intel MKL, including on AArch64; macOS uses Apple's Accelerate framework.

The regression suite is validated on Linux x86-64 and macOS arm64 (Apple Clang 21). Windows and MinGW64 are not covered by that validation. The build writes the executable to `build/Release/gcta` (`build/Release/gcta.exe` on Windows).

## Configure and build

The presets read `MKL_DIR` and the optional `GCTA_LEGACY_REFERENCE` and `GCTA_REQUIRE_REFERENCE` from the environment, and `cmake --preset release` configures `build/Release`:

```sh
export MKL_DIR=/opt/intel/oneapi/mkl/latest/lib/cmake/mkl  # Linux and Windows
cmake --preset release
cmake --build build/Release -j8
```

For a manual configure with CMake 3.16, add `-DMKL_DIR="$MKL_DIR"` on Linux and Windows and omit it on macOS:

```sh
cmake -DCMAKE_BUILD_TYPE=Release -G Ninja -B build/Release -S .
cmake --build build/Release -j8
```

Configure with `-DGCTA_ENABLE_CUDA=ON` (Linux/Windows with the CUDA Toolkit, `cuBLAS` and `cuSOLVER`) to compile the optional NVIDIA GPU backend for `gcta::linalg` (selectable at run time with `--device cuda`, e.g. on `gcta grm build`). The default remains `GCTA_ENABLE_CUDA=OFF` with zero CUDA dependencies; macOS rejects `GCTA_ENABLE_CUDA=ON` at configure time. On macOS, `GCTA_ENABLE_METAL=ON` is enabled by default using the built-in `Metal` and `MetalPerformanceShaders` frameworks (`--device metal` accelerates FP32 operators on `grm build`, `ld matrix`, `ld score`, `ld prune`, `mlma model` and `mlma loco`; pass `-DGCTA_ENABLE_METAL=OFF` to build the stub instead). Non-macOS hosts reject `GCTA_ENABLE_METAL=ON`.

Configure with `-DGCTA_LEGACY_REFERENCE=<pinned gcta>` to register the differential tests against a reference binary. `GCTA_REQUIRE_REFERENCE=ON` turns a missing or nonexistent reference into a configure error. See [Differential reference binary](development/dev.md#differential-reference-binary) for the pinned reference's policy, checksum verification and rebuild instructions.

## Tests and gates

The regression suite builds by default (`GCTA_BUILD_TESTING=ON`). It combines C++ unit tests, Python regression scenarios with independent numerical oracles, format and error paths, 1/4-thread comparisons, and audits (CLI ledger, coding style). Run it with:

```sh
ctest --test-dir build/Release --output-on-failure -j8
```

After a plain `ctest` run, remove passed-test outputs with `cmake --build build/Release --target test-output-clean`; failed tests keep theirs.

Run the full gate before a commit:

```sh
tests/run_coverage.sh build/Coverage
tests/run_sanitizer.sh build/Sanitizer
```

Gate policy, coverage floors, sanitizer exemptions and reference details are in [Regression requirements](development/dev.md#regression-requirements).

`tests/run_coverage.sh` deletes and reconfigures its build directory. On Linux it requires `gcovr` and `gcov` and writes text, HTML details, JSON summary and Cobertura XML reports under `build/Coverage/coverage`; override the tools with `GCOVR` and `GCOV`. On macOS it finds `llvm-cov` and `llvm-profdata` from the Command Line Tools with `xcrun` and writes `coverage.txt` and `coverage.json`; override their paths with `LLVM_COV` and `LLVM_PROFDATA`. On macOS `llvm-cov export` warns that `N functions have mismatched data`: Apple Clang records every header function that a binary includes without using with a zero hash, and the warning counts those placeholders whose function another test binary executed; the real record is loaded in their place, so the numbers of the report are unaffected. Coverage defaults to 8 build jobs (`BUILD_JOBS`) and 8 test jobs (`TEST_JOBS`, with `JOBS` as a fallback); `MIN_LINE_COVERAGE`, `MIN_FILE_LINE_COVERAGE` and `MIN_BRANCH_COVERAGE` override the [documented floors](development/dev.md#regression-requirements). `MKL_DIR` and `GCTA_LEGACY_REFERENCE` are forwarded when set.

`tests/run_sanitizer.sh` reconfigures and reuses its build directory. It runs the integration tests and every unit test except the [documented exclusions](development/dev.md#regression-requirements) under AddressSanitizer and UndefinedBehaviorSanitizer, then selected leak-sensitive scenarios under LeakSanitizer on Linux and under the macOS `leaks` tool on Apple Clang, whose runtime has no LeakSanitizer. The macOS step builds an unsanitized `gcta` (RelWithDebInfo, target `gcta` only, about 1 GB) in `<build>-leaks` beside the sanitizer build and reuses it between runs. `JOBS` (default 4) sets build and test parallelism; `MKL_DIR`, `GCTA_LEGACY_REFERENCE` and `GCTA_REQUIRE_REFERENCE` are forwarded.

`style.audit` registers only when `clang-format` and `ruff` are on `PATH`; configure with `-DGCTA_REQUIRE_STYLE_TOOLS=ON` to fail instead of skipping when either is missing.

## Install

CMake installs the runtime only; static archives stay build-only. Set `CMAKE_INSTALL_PREFIX` at configure time (for example, add `-DCMAKE_INSTALL_PREFIX="$HOME/.local"`), or choose the prefix at install time:

```sh
cmake --install build/Release                              # configured prefix
cmake --install build/Release --prefix /opt/gcta           # override
DESTDIR=/tmp/gcta-stage cmake --install build/Release      # stage configured prefix
```

On Unix the default prefix is `/usr/local`; `DESTDIR` stages the selected prefix under a package root. Linux and macOS also create an empty `lib` directory for packaging.

On Linux the install RPATH contains `$ORIGIN/../lib` and the configured external link directories, including MKL, so external libraries must stay at those locations or be reachable through the system loader configuration. On macOS the executable links Homebrew dependencies by absolute path; `scripts/mac/build.sh` rewrites them for a package.

### The `gcta_linalg` package

The `gcta::linalg` operator library is not part of that installation. It ships as its own relocatable CMake package, built from the standalone [linalg/](../linalg/) project, which needs none of the GCTA third-party stack:

```sh
scripts/package_linalg.sh                # build/gcta_linalg-<os>-<arch>.tar.gz
```

The tarball has one install tree per math backend, each with `include/` and `lib/cmake/gcta_linalg/`: `mkl/` and `eigen/` on Linux, `eigen/` on macOS. The script builds the variants into `build/Linalg/` and has [tests/linalg_package_consumer](../tests/linalg_package_consumer) consume every tree, staged and again after extraction, before it publishes the archive. `MKL_DIR` names the directory of `MKLConfig.cmake`, `Eigen3_DIR` the directory of `Eigen3Config.cmake` (the default fetches Eigen 3.4.0 through CPM), `GCTA_LIBOMP_ROOT` the libomp prefix on macOS (default: the Homebrew prefixes), `GCTA_LINALG_ARCH` sets the `-march` flag compiled into the archives and `JOBS` the build parallelism.

A project consumes a tree with `find_package(gcta_linalg)` after pointing `gcta_linalg_DIR` at its `lib/cmake/gcta_linalg` directory, or `CMAKE_PREFIX_PATH` at the tree, and links `gcta::linalg`. The imported targets need CMake 3.18 or newer, the target `Eigen3::Eigen` at version 3.4.0 and, for the `mkl` tree, `MKL::MKL` with the LP64 interface; they find what is missing themselves when it is not provided. They carry the Eigen definitions, the `-march` flag and the math library, so a consumer adds none of them itself and must not override the architecture flag: Eigen types cross the library boundary. The targets link OpenMP for the archives but pass none of its compile options, which the installed headers do not need. A consumer that writes `#pragma omp` or includes `<omp.h>` therefore calls `find_package(OpenMP)` itself and links `OpenMP::OpenMP_CXX`; without that its pragmas have no effect. The CI of Linux and macOS builds and consumes the package; `linalg/CMakeLists.txt` stops at configure time for the CUDA backend and Windows, and on macOS for the Accelerate backend, which reports through GCTA's Logger.

## Portable packages and automated releases

`scripts/linux/package.sh` packages an existing `build/Release` build as both `build/gcta-linux-<arch>.tar.gz` and `build/gcta-linux-<arch>.AppImage`. Set `APP_IMAGE_TOOL_BIN` and `APP_IMAGE_RUNTIME_FILE` to the pinned appimagetool and type-2 runtime files. The tarball has a flat layout: `gcta` and its non-system shared libraries, including MKL dispatch kernels and OpenBLAS, sit in one directory and resolve through `$ORIGIN`. The AppImage carries the same payload in its standard internal `usr/bin`/`usr/lib` layout. Linux packages target Ubuntu 22.04 / glibc 2.35 or newer; glibc and the dynamic loader remain part of the host system.

`scripts/mac/build.sh` creates `build/gcta-macos-<arch>.tar.gz` with the same flat portable layout, using `@executable_path` for bundled dylibs. Both packaging paths run smoke checks; the Linux release workflow additionally tests the tarball and AppImage in an Ubuntu 22.04 container without the build dependencies and compares their MKL and OpenBLAS results.

The Linux and macOS release workflows also run `scripts/package_linalg.sh` and publish `gcta_linalg-<os>-<arch>.tar.gz`, the CMake package of the `gcta::linalg` library ([The `gcta_linalg` package](#the-gcta_linalg-package)), with the other assets.

The nightly workflow builds `main` and `dev` every day and updates the rolling `nightly-main` and `nightly-dev` prereleases. Every other pushed tag, regardless of its source branch, builds the same three packages and creates or updates a permanent release for that tag. Each release includes SHA-256 checksums; only the publish job receives `contents: write`.

## macOS

The build uses Apple Clang and OpenMP. Release builds enable ThinLTO and dead-stripping by default (`-DGCTA_ENABLE_LTO=OFF` disables them). Install the toolchain and native dependencies with Homebrew:

```sh
brew install cmake ninja libomp
```

The configuration searches Homebrew `libomp` under `/opt/homebrew/opt/libomp` and `/usr/local/opt/libomp`; set `GCTA_LIBOMP_ROOT` to the prefix of another installation.

Ordinary builds do not need `dylibbundler`; packaging with `scripts/mac/build.sh` does:

```sh
brew install dylibbundler
```

Keep the Homebrew Python: the BGEN drivers locate libzstd through ctypes, and an isolated venv on that interpreter installs the pinned style tools without replacing it. Use the same releases as CI (clang-format 23.1.5 and ruff 0.17.6):

```sh
python3 -m venv build/style-tools
build/style-tools/bin/python -m pip install --upgrade pip
build/style-tools/bin/python -m pip install 'clang-format==23.1.5' 'ruff==0.17.6'
export PATH="$PWD/build/style-tools/bin:$PATH"
export CPM_SOURCE_CACHE="$HOME/.cache/CPM"  # optional: reuse the CPM package cache
```

On macOS arm64 the differential against the pinned Linux reference binary and the `analysis.he.perturbed` test are unavailable. Use the `build/style-tools` versions for `style.audit`; the `clang-format` bundled with the Command Line Tools cannot read `.clang-format`, and other releases may format differently.

`scripts/mac/build.sh` packages the release through the release preset: it stages the installation with `cmake --install --prefix`, so the build directory keeps the configuration the developer gave it, and bundles the runtime libraries with `dylibbundler`. It refuses to archive a package whose bundled libraries require a newer macOS than the executable's deployment target, because the linker only warns about such libraries; build the release package on the oldest supported macOS, or set `GCTA_PACKAGE_MIN_MACOS` to state a higher floor. The macOS CI job builds the package on `macos-15` for that reason.

## Windows

Use the supplied toolchain file; when required for a local build, apply `third_party/plink_windows_clang.patch` under the [third-party policy](../AGENTS.md#third-party-policy).

```sh
cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_TOOLCHAIN_FILE="cmake/win-toolchain.cmake" -DLLVM_ROOT="<your_llvm_path>" -DMKL_DIR="<your_mkl_cmake_path>" -G Ninja -B build/Release -S .
cmake --build build/Release
```
