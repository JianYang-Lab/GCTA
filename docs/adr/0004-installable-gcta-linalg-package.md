# An installable `gcta::linalg` package for other projects

ADR 0001 placed `gcta::linalg` behind a link-time backend seam and ADR 0002 made
its backend selectable at run time. The operators, `ExecutionContext`,
`MatrixView` and the dense solvers are useful outside GCTA: SMR computes LD
matrices and eigendecompositions with the same kernels. The GCTA build keeps
the library as a build-only static archive inside the module graph, so another
project could only use it by adding the GCTA source tree with
`add_subdirectory()`, which needs the whole checkout and still leaves the
library's compiler interface to be reconstructed by hand.

## Decisions

- **A standalone project owns the package**: `linalg/CMakeLists.txt` builds
  `src/linalg` with one math backend and none of the other GCTA modules, and
  installs the archives, the public headers with the infra headers they
  include, the generated `infra/backend_selection.h` and a
  `gcta_linalgConfig.cmake`. A consumer uses `find_package(gcta_linalg)` and
  links `gcta::linalg`; the GCTA build itself does not include `linalg/` and
  its installation stays runtime-only.
- **One install tree per math backend**: the release tarball
  `gcta_linalg-<os>-<arch>.tar.gz` carries `mkl/` and `eigen/` on Linux and
  `eigen/` on macOS, built from the same sources with
  `GCTA_LINALG_MATH_BACKEND`. A project selects the tree that matches the math
  library it links itself; the trees never share a prefix, so their generated
  `backend_selection.h` cannot collide.
- **The package names only what a consumer provides again**: the exported
  targets reference `Eigen3::Eigen`, `OpenMP::OpenMP_CXX` and `MKL::MKL`, and
  the configuration file finds what the consumer did not already provide. The
  build tree's Eigen target, the MKL include directory of the build machine
  and the warning interface stay on the build side of the exported interfaces.
- **The compiler interface travels with the package**: the imported
  `gcta::math_abi` carries the Eigen definitions, the `-march` flag compiled
  into the archives and the math library. Eigen types cross the library
  boundary, and GCTA already relies on every translation unit seeing the same
  definitions (`cmake/GCTAPlatform.cmake`); a consumer therefore adds none of
  them itself and cannot drop the architecture flag.
- **The package is validated by consuming it**: the CTest
  `install.linalg_package` runs `tests/linalg_package_smoke.cmake`, which
  configures `linalg/` on its own, installs the variants of the platform,
  checks that no installed file names the tree it was built in, and builds and
  runs `tests/linalg_package_consumer` against each installed tree.
  `scripts/package_linalg.sh` runs the same consumer against the staged
  and the extracted trees before publishing the tarball, and the release
  workflows of Linux and macOS publish the archives with the other assets.
- **Validated platforms and backends only**: the package covers Linux with MKL
  and the Eigen fallback and macOS with the Eigen fallback, where
  `GCTA_LINALG_MATH_BACKEND=auto` selects it. `linalg/CMakeLists.txt` stops at
  configure time for `GCTA_ENABLE_CUDA`, Windows and, on macOS, for `mkl` and
  `accelerate`: the Accelerate backend reports its failures through GCTA's
  Logger, which the package does not carry, and the Metal frameworks and the
  Accelerate include directory are properties of the build machine that no
  consumer test covers yet. An untested package would fail at the consumer
  instead of at configure time.

## Consequences

- `src/infra/backends/eigen/` and `include/infra/backends/eigen/` hold the
  Eigen fallback as a backend axis directory, so the generated
  `backend_selection.h` stays a relative include in an installed tree.
- `cmake/GCTAPlatform.cmake` and `cmake/GCTAModule.cmake` read the source
  root from `GCTA_SOURCE_DIR`, which defaults to `PROJECT_SOURCE_DIR`; the
  standalone project is rooted one directory lower and sets it explicitly.
- A consumer needs CMake 3.18 or newer (the configuration file aliases the
  imported targets), Eigen 3.4.0 as `Eigen3::Eigen` and, for the `mkl` tree,
  MKL with the LP64 interface. A consumer that found a different MKL interface
  first gets a `gcta_linalg_NOT_FOUND_MESSAGE` instead of a link that
  silently mismatches.
- The lookup of the keg-only Homebrew libomp that Apple Clang needs lives in
  `cmake/GCTALibOMP.cmake`, which the GCTA build, the standalone project and
  the installed configuration include, so the package and its consumers find
  the same OpenMP on macOS.
- Publishing the package for another math backend, for the CUDA or Metal
  backend or for another operating system requires a consumer test for it
  first.
