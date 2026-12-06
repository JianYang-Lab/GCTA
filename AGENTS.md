# GCTA development

Build: `cmake -DMKL_DIR=<mkl_cmake_path> -G Ninja -B build/Release -S . && cmake --build build/Release -j8`
Test: `ctest --test-dir build/Release -j8`
Full gate before every commit: `tests/run_coverage.sh build/Coverage`, then `tests/run_sanitizer.sh build/Sanitizer`.
Differential reference (never replace): `/home/kai/.cache/gcta-reference-2357c4a/gcta64` via `GCTA_LEGACY_REFERENCE` at configure time.

Pinned-reference differential scenarios must stay byte-identical; invalid inputs get explicit errors.
Never touch `third_party/` or `cmake/CPM.cmake`.

Rules and layout: `docs/development/naming.md` and `docs/development/dev.md`.
Known issues and preserved legacy quirks: `docs/development/known_issues.md`.
Agent skill: `.opencode/skills/gcta-development/SKILL.md`.
Format with clang-format for C/C++ and ruff for Python; `ctest -R style.audit` enforces the rules.
