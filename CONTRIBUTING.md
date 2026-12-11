# Contributing to GCTA

## Before you start

Read [`AGENTS.md`](AGENTS.md), [`docs/development/dev.md`](docs/development/dev.md)
and [`docs/development/naming.md`](docs/development/naming.md). They define the
build graph, the typed command architecture, the verification gates, and the
identifier and file rules. [`docs/README.md`](docs/README.md) indexes all
documentation.

## Build prerequisites

The full list is in [`docs/build/build.md`](docs/build/build.md). In short:

- CMake 3.16+ for a manual configure, or 3.21+ for `cmake --preset`.
- Ninja and a C++17 compiler (GCC 7.0+ or Clang 8.0+).
- Intel MKL on Linux and Windows; GSL on every non-Windows platform.
- Python 3.10 or later for the test suite.
- The plink-ng submodule: `git submodule update --init`.

## Configure and build

The presets read `MKL_DIR` and the optional `GCTA_LEGACY_REFERENCE` from the
environment:

```sh
export MKL_DIR=/opt/intel/oneapi/mkl/latest/lib/cmake/mkl
export GCTA_LEGACY_REFERENCE=/path/to/pinned/gcta64   # optional
cmake --preset release
cmake --build build/Release -j8
```

`release`, `coverage` and `sanitizer` configure `build/Release`,
`build/Coverage` and `build/Sanitizer`. A manual configure is also supported:

```sh
cmake -DCMAKE_BUILD_TYPE=Release -DMKL_DIR="$MKL_DIR" \
    -DGCTA_LEGACY_REFERENCE="$GCTA_LEGACY_REFERENCE" -G Ninja -B build/Release -S .
cmake --build build/Release -j8
```

## Tests and gates

Run the suite after every change:

```sh
ctest --test-dir build/Release --output-on-failure -j8
```

Before a commit, run the full gate:

```sh
tests/run_coverage.sh build/Coverage
tests/run_sanitizer.sh build/Sanitizer
```

- `tests/run_coverage.sh` enforces the line and branch floors. It requires GCC
  with `gcovr` and `gcov` on Linux, and the `llvm-profdata` and `llvm-cov` of
  the Command Line Tools on macOS, where the branch figures come from llvm-cov
  and are not comparable with gcovr's.
- `tests/run_sanitizer.sh` requires GCC's libasan on Linux and runs the
  integration tests and the unit tests (except the two documented exclusions)
  under ASan/UBSan, plus the leak-sensitive non-PGEN drivers under LSan. It also
  runs on macOS with Apple Clang, whose runtime has no LeakSanitizer.
- `style.audit` (`ctest -R style.audit`) checks clang-format, ruff, include
  order, `#pragma` rules, and the naming rules. It registers only when
  `clang-format` and `ruff` are on `PATH`. CI checks with clang-format 23.1.5
  and ruff 0.17.6 (`python -m pip install clang-format==23.1.5
  ruff==0.17.6`); the macOS job installs the same releases into an isolated
  venv. clang-format 21 and older cannot read `.clang-format`.
- Differential tests compare typed commands with the pinned reference binary
  configured through `GCTA_LEGACY_REFERENCE`. See
  [`docs/development/dev.md`](docs/development/dev.md) for how to rebuild the
  reference from commit `2357c4a` when no local copy exists.

The suite is validated on Linux x86-64 and macOS arm64. Windows and MinGW64
require separate validation.

## Coding style

- Follow [`docs/development/naming.md`](docs/development/naming.md) for
  identifiers, data members, loop variables, file names, and abbreviations.
- Format C and C++ with `clang-format`; format and lint Python with `ruff`
  (`ruff.toml` at the repository root).
- Keep changes scoped to the task. Do not mix refactors, renames, formatting,
  or documentation updates into an unrelated fix.
- Include a *why* comment for non-obvious logic; do not restate the code.
- Reuse the existing module, workflow, loader, and analysis layers instead of
  adding parallel abstractions.
- Do not modify `third_party/` or `cmake/CPM.cmake`. A local Windows build may
  apply `third_party/plink_windows_clang.patch` to the plink-ng submodule, but
  the patched submodule files must not be committed.

## Commits and pull requests

- One logical change per commit. Every commit should build and pass the
  relevant tests.
- Use Conventional Commits: `type(scope): imperative subject`, at most 72
  characters. Common types are `feat`, `fix`, `refactor`, `test`, `docs`,
  `build`, and `chore`. Explain the *what* and *why* in the body when the
  change is not obvious.
- Stage specific files (or use `git add -p`) and review `git diff --staged`
  before committing. Do not use a blind `git add -A`.
- Do not rewrite history that has been pushed, and do not amend pushed
  commits.
- In the pull request, state what changed, why, which commands ran, and the
  result. Call out anything that could not be verified and why.
- Update the family's section in
  [`docs/development/cli_specs.md`](docs/development/cli_specs.md) when a
  typed command or option changes, and update
  [`docs/development/known_issues.md`](docs/development/known_issues.md) when a
  documented defect is fixed or a preserved quirk is intentionally changed.
