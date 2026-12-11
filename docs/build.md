# Build GCTA

## Requirements

Prerequisites:

- CMake 3.16 or later for a manual configure; CMake 3.21 or later for `cmake --preset` (`CMakePresets.json` declares `cmakeMinimumRequired` 3.21).
- Ninja.
- A C++17 compiler: GCC later than 7.0, or Clang later than 8.0 (`cmake/GCTAOptions.cmake` rejects anything else with `VERSION_GREATER`).
- Intel MKL on Linux and Windows (`cmake/GCTAPlatform.cmake` calls `find_package(MKL REQUIRED)` on both).
- GSL on every non-Windows platform (`cmake/GCTADependencies.cmake` calls `find_package(GSL REQUIRED)`).
- Python 3.10 or later when the tests are built (the default; `find_package(Python3 REQUIRED COMPONENTS Interpreter)` runs when `GCTA_BUILD_TESTING` is on; the style audit and the regression drivers use syntax that older interpreters reject).

Initialize the plink-ng submodule before configuring:

```sh
git submodule update --init
```

CPM fetches Eigen 3.4.0, Boost 1.86.0, CLI11 2.7.2, fmt 11.2.0, spdlog 1.15.3, the zlib 1.3.1 headers, zstr 1.2.0, zstd 1.5.6, and the SQLite 3.46.0 amalgamation; spdlog reuses the fetched header-only fmt. On Linux and macOS the executable links the system `libz` at run time instead of the fetched copy, because deflate output differs between zlib implementations and gzip artifacts must stay byte-identical to the differential reference. Linux always requires Intel MKL, including on AArch64; OpenBLAS is not wired as a build backend. On macOS the build uses Apple's Accelerate framework.

The regression suite is validated on Linux x86-64 and macOS arm64 (Apple Clang 21). Windows and MinGW64 are not covered by that validation. The build writes the executable to `build/Release/gcta64`.

## Linux

Configure and build:

```sh
# Example: /opt/intel/oneapi/mkl/latest/lib/cmake/mkl
cmake -DCMAKE_BUILD_TYPE=Release -DMKL_DIR="<your_mkl_cmake_path>" -G Ninja -B build/Release -S .
cmake --build build/Release
```

Regression tests build by default (`GCTA_BUILD_TESTING=ON`). The suite combines C++ unit tests, Python regression scenarios with independent numerical oracles, format and error paths, 1/4-thread comparisons, and audits (CLI ledger, coding style). Run it with:

```sh
ctest --test-dir build/Release --output-on-failure -j 4
```

Configure with `-DGCTA_ENABLE_CUDA=ON` (Linux/Windows with the CUDA Toolkit, `cuBLAS` and `cuSOLVER`) to compile the optional GPU backend for `gcta::linalg` (selectable at run time with `--device cuda`, e.g. on `gcta64 grm build`). The default remains `GCTA_ENABLE_CUDA=OFF` with zero CUDA dependencies; macOS rejects `GCTA_ENABLE_CUDA=ON` at configure time. CI compiles this configuration in a CUDA container on every push to `main` or `dev` and on every pull request; that runner has no GPU, so `linalg.cuda.operators` reports a skip there.

Configure with `-DGCTA_LEGACY_REFERENCE=<pinned gcta64>` to also register the differential tests against a reference binary. Two further gates exist: `tests/run_coverage.sh` (coverage with per-file and branch floors; GCC with `gcovr` and `gcov` on Linux, Apple Clang with the `llvm-profdata` and `llvm-cov` of the Command Line Tools on macOS) and `tests/run_sanitizer.sh` (AddressSanitizer and UndefinedBehaviorSanitizer over the integration tests and every unit test except the two documented exclusions, plus the LeakSanitizer drivers; GCC's libasan on Linux). On macOS the sanitizer gate runs with Apple Clang, whose linked runtime provides AddressSanitizer and UndefinedBehaviorSanitizer but no LeakSanitizer, and the coverage gate reports llvm-cov's line and branch counts, which are not the same metric as gcovr's. Both rebuild their own `build/Coverage` or `build/Sanitizer` directory. The coverage gate writes text, HTML, JSON-summary and Cobertura XML reports under `build/Coverage/coverage`, uses 8 build and test jobs by default (`BUILD_JOBS` and `TEST_JOBS`, with `JOBS` as a backward-compatible test override), and accepts `GCOVR`, `GCOV` and `MKL_DIR` when the defaults do not fit. `MIN_LINE_COVERAGE`, `MIN_FILE_LINE_COVERAGE` and `MIN_BRANCH_COVERAGE` override the documented coverage floors.

Install to the configured prefix, or stage the installation with `DESTDIR`:

```sh
cmake --install build/Release
# Optional: installs under /tmp/gcta-install/usr/local by default
DESTDIR=/tmp/gcta-install cmake --install build/Release
```

The installed executable finds bundled libraries through `$ORIGIN/../lib`. MKL and other external libraries must remain available at their configured locations or through the system loader configuration.

## macOS

The build uses Apple Clang and OpenMP. Install the toolchain and the native dependencies with Homebrew, plus `dylibbundler` if you want to package a release. Keep the Homebrew Python: the BGEN drivers locate libzstd through ctypes, and an isolated venv on that interpreter installs the pinned style tools without replacing it. The configuration searches Homebrew `libomp` under `/opt/homebrew/opt/libomp` and `/usr/local/opt/libomp`; set `GCTA_LIBOMP_ROOT` to the prefix of another installation.

```sh
brew install cmake ninja libomp gsl
python3 -m venv build/style-tools
build/style-tools/bin/python -m pip install --upgrade pip
build/style-tools/bin/python -m pip install 'clang-format==23.1.5' 'ruff==0.17.6'
export PATH="$PWD/build/style-tools/bin:$PATH"
export CPM_SOURCE_CACHE="$HOME/.cache/CPM"   # optional: reuse the CPM package cache
cmake --preset release
cmake --build build/Release -j8
ctest --test-dir build/Release --output-on-failure -j8
```

Regression status on macOS arm64 (Apple Clang 21):

- The suite runs on macOS. BLAS-dependent scenarios read per-platform baselines from `tests/baselines/<sys.platform>/` and fall back to the shared baselines when no override exists, and a few unit assertions have Apple-specific forms. `cli.typed_*` differential scenarios skip the legacy side unless `GCTA_LEGACY_REFERENCE` names a reference binary. The test drivers and the benchmark pin the BLAS thread count with `MKL_NUM_THREADS` and, because Accelerate reads neither it nor `OMP_NUM_THREADS`, with `VECLIB_MAXIMUM_THREADS`.
- Apple builds evaluate the folded operator's panel products through the linked GEMM backend (Accelerate); K23 in `docs/development/known_issues.md` records why the row keeps `HostFoldedBlas.cpp`. Non-Apple builds keep the original Eigen expressions.
- Not available on macOS: the differential against the pinned Linux reference binary and the `analysis.he.perturbed` test. `style.audit` registers only when `clang-format` and `ruff` are on `PATH`: use the releases CI checks (clang-format 23.1.5 and ruff 0.17.6 from the `build/style-tools` venv), because the `clang-format` bundled with the Command Line Tools cannot read `.clang-format` and other releases may format differently. Configure with `-DGCTA_REQUIRE_STYLE_TOOLS=ON` to fail instead of skipping when they are missing.

`scripts/mac/build.sh` packages the release through the release preset: it stages the installation with `cmake --install --prefix`, so the build directory keeps the configuration the developer gave it, and bundles the runtime libraries with `dylibbundler`. It refuses to archive a package whose bundled libraries require a newer macOS than the executable's deployment target, because the linker only warns about such libraries; build the release package on the oldest supported macOS, or set `GCTA_PACKAGE_MIN_MACOS` to state a higher floor. The macOS CI job builds the package on `macos-15` for that reason.

## Windows

Use the supplied toolchain file and apply the plink-ng patch in `third_party/` when required:

```sh
cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_TOOLCHAIN_FILE="cmake/win-toolchain.cmake" -DLLVM_ROOT="<your_llvm_path>" -DMKL_DIR="<your_mkl_cmake_path>" -G Ninja -B build/Release -S .
cmake --build build/Release
```

Windows and MinGW64 are not covered by the current Linux regression validation.
