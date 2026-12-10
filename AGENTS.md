# GCTA development

Build: `cmake -DMKL_DIR=<mkl_cmake_path> -G Ninja -B build/Release -S . && cmake --build build/Release -j8`
Test: `ctest --test-dir build/Release -j8`
Full gate before every commit: `tests/run_coverage.sh build/Coverage`, then `tests/run_sanitizer.sh build/Sanitizer`.
Both gates also run on macOS arm64 (Apple Clang): coverage through `llvm-cov`, sanitizers without LeakSanitizer.
Differential reference (never replace): pass `GCTA_LEGACY_REFERENCE=<pinned gcta64>` at configure time. The local cache is `/home/kai/.cache/gcta-reference-2357c4a/gcta64`; `docs/development/dev.md` explains how to rebuild it from commit `2357c4a` when that path does not exist.

Pinned-reference differential scenarios must stay byte-identical; invalid inputs get explicit errors.
Never touch `third_party/` or `cmake/CPM.cmake`. The one exception is a local Windows build, which may apply `third_party/plink_windows_clang.patch` to the plink-ng submodule; do not commit the patched submodule files.

Rules and layout: `docs/development/naming.md` and `docs/development/dev.md`.
Known issues and preserved legacy quirks: `docs/development/known_issues.md`.
Typed CLI contracts: `docs/development/cli_specs.md`; update the family's section when a command or option changes. `docs/README.md` indexes all documentation.
Agent skill: `.opencode/skills/gcta-development/SKILL.md`.
Format with clang-format for C/C++ and ruff for Python; `ctest -R style.audit` enforces the rules.
