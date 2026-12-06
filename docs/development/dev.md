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
src/infra/                      include/infra/
```

The intentional file-level exceptions are:

- `GenotypeGRM.cpp`, `GenotypeMKL.cpp`, and `GenotypeSummary.cpp` implement `GenotypeData` members declared in `include/data/individual/GenotypeData.h`.
- The `src/cli/Legacy*Options.cpp` option-family translation units share the CLI catalogue and parser headers instead of defining one header per source file.
- `MROptions.cpp` implements the option helpers declared in `include/analysis/mendelian_randomization/MRAnalysis.h`.
- `main.cpp` is the executable entry point and has no corresponding header.

Module groups (each group compiles into the module target of the same architecture layer; see Build rules for the exact target list):

- `cli` (`gcta_cli`, with `OptionFile.cpp` retained as the legacy `optionfile` target): the authoritative flag catalogue (`LegacyOptionSpec.cpp`), safe typed option parsing, subcommand translation (`Subcommand.cpp`), and the legacy validation and dispatch (`LegacyOptions.cpp`: `parse_legacy_invocation`, `validate_legacy_invocation`, `dispatch_legacy_invocation`).
- `data/individual` (`gcta_data`, plus the legacy `geno`/`referencedata`/`genotypedata`/`genotypegrm`/`genotypemkl`/`genotypesummary` targets): individual-level phenotype, marker, genotype and covariate processing, reference-genotype access, and the shared `GenotypeData` state used by the legacy drivers; `data/individual/formats` holds BGEN variant metadata, compressed payload, dosage decoding, and the PLINK/BGEN readers and writers.
- `data/summary` (`gcta_data`): summary-level association statistics and association summary output.
- `analysis/reml` (`gcta_analysis_reml`, workflows in `gcta_workflows`): the REML optimizer, report, sample layout and the univariate, bivariate and within-family workflows.
- `analysis/he` (`gcta_analysis_he`): HE regression on sparse relationships and vectorized pair products.
- `analysis/grm` (`gcta_analysis_grm`): GRM construction, manipulation, sparse GRM input and relationship I/O.
- `analysis/mlma`, `analysis/fastgwa`, `analysis/cojo`, `analysis/fastbat` (`gcta_analysis_mlma`/`_fastgwa`/`_cojo`/`_fastbat`): the association analyses, including the saddlepoint approximation shared by fastGWA and fastBAT.
- `analysis/ld`, `analysis/pca`, `analysis/population` (`gcta_analysis_ld`/`_pca`/`_population`): LD scores and pruning, PC adjustment and projection, and Fst/PAA/IBC.
- `analysis/mendelian_randomization` (`gcta_analysis_mendelian_randomization`): GSMR and mtCOJO.
- `analysis/eqtl` (`gcta_analysis_eqtl`): expression input, ERM, and eCOJO.
- `analysis/simulation` (`gcta_analysis_simulation`): GWAS and trait simulation.
- `analysis/stat` (`gcta_stat`): shared statistical helpers (`stat_lib`, `distributions`, `liability_scale`).
- `infra` (`gcta_infra`): the spdlog-backed `Logger`, string/vector/file utilities (`string_utils`, `vector_utils`, `file_utils`), system and memory information, the numeric backend (MKL/OpenBLAS selection, `numeric_backend.h`) with matrix inversion, threading and the zlib stream wrapper.
- `linalg` (`gcta_linalg`, `gcta_linalg_cpu`): the backend-independent operator layer and the CPU backend kernels, selected at link time by the final composition.

The PC-adjustment workflow still shares the legacy summary-statistics support, and the statistical helpers in `analysis/stat` and the string helpers in `infra/string_utils.h` have not been consolidated with the v2 modules; do not replace them merely for architectural symmetry.

## Option dispatch

`src/main.cpp` registers modules in a fixed order. A module implements:

- `register_option(options)`: consumes its options and returns whether it claims the main analysis slot.
- `process_main()`: constructs its data objects and runs the analysis.

Only one main module may run. A main module is selected only when every command-line flag is listed in `supported_flags_v2`, which is generated from the same catalogue as the legacy parser (`src/cli/LegacyOptionSpec.cpp`); otherwise the command falls back to the legacy dispatcher in `src/cli/LegacyOptions.cpp`. When two modules share an input flag, only the module that actually runs should consume it. Preserve existing CLI flags and fallback behavior when adding a module.

Subcommands (`gcta64 greml ...`, `cojo select ...`, `fastbat gene ...` and so on) are translated into the canonical legacy flags by `cli::translate_subcommand` before the ACAT pre-scan; raw `--flag` invocations pass through unchanged.

Use `Pheno`, `Marker`, and `Geno` for v2 genotype input. `Geno::loop_double()` accepts extracted-marker indices, while marker-management functions may use raw BIM indices; do not mix these index spaces. For ordinary BED input, centered and standardized `GenoBufItem::geno_` values use allele-frequency scaling, matching the legacy GSMR convention.

## Build rules

Module targets are architecture-owned: all sources of one module compile into one static library (`src/**/CMakeLists.txt`), and every project module is created through `gcta_add_module` (`cmake/GCTAModule.cmake`), which applies the common include directories, the shared external usage requirements (`Boost`, `Eigen`, `Spectra`, `sqlite3`, Linux `gcta::math_abi`) and the warning policy. Intra-project dependencies are stated as explicit `target_link_libraries` calls in the module's own file, so the link graph stays greppable. Do not add new source files with globs and do not bypass `gcta_add_module` for project-owned libraries.

The module targets are:

| Target | Sources |
|---|---|
| `gcta_infra` | all of `src/infra` |
| `gcta_linalg`, `gcta_linalg_cpu` | the operator layer and the CPU backend (`src/linalg`) |
| `gcta_data` | `src/data/individual` formats and helpers, `Pheno`/`Marker`/`Covar`, `src/data/summary` |
| `gcta_stat` | `src/analysis/stat` |
| `gcta_workflows` | every `*Workflow.cpp` orchestration source |
| `gcta_cli` | all of `src/cli` except `OptionFile.cpp` |
| `gcta_analysis_<family>` | `src/analysis/<family>` minus workflow sources (reml, he, grm, mlma, fastgwa, cojo, fastbat, ld, pca, population, mendelian_randomization, eqtl, simulation) |

Seven legacy per-source targets stay out of the folded modules because their upward or native edges would drag unrelated members into every consumer or would close a cycle: `genotypedata`, `genotypegrm`, `genotypemkl`, `genotypesummary`, `geno`, `referencedata`, `optionfile`. `ReferenceData` constructs `Geno`, and `Geno` consumes `Pheno`/`Marker` from the data module; folding `ReferenceData` into `gcta_data` would therefore close a `gcta_data <-> geno` cycle, so `referencedata` is its own target sitting above both (`referencedata -> geno -> gcta_data`, nothing depends on it downward), keeping the declared module graph acyclic without relying on repeated static archives.

Analysis modules must not link `gcta_linalg_cpu`. They see only the operator/front-end layer (or no linalg target at all): `GRMBuilder.cpp` calls the backend-selection points declared in `linalg/Gemm.h`/`linalg/Syrk.h`, so `gcta_analysis_grm` records its frontend dependency with `gcta_linalg`. The CPU backend is linked once, after the application graph, through the `gcta_linalg_cpu` dependency carried by `gcta_cli` — the final application graph, not the individual analysis libraries, owns backend selection. The `gcta64` composition links the application root (`gcta_cli`, `gcta_infra`) plus the native surfaces (`Pgenlib`, `sqlite3`, `libzstd`, `Threads`, `zlib`, `dl`, `GSL`). It also pins `gcta_analysis_fastgwa` immediately after `gcta_cli`: the former per-source link order selects FastFAM's `PartialPivLU<MatrixXd>` instantiation rather than ECOJO's different per-TU instantiation, which is required for byte-identical REML results. This preserves link-time backend selection: no analysis archive hard-codes a backend. `GCTA_GRM_SYRK` stays a PRIVATE definition of `gcta_analysis_grm` (`GRMBuilder.cpp` is its sole user).

Namespaced aliases (`gcta::infra`, `gcta::data`, `gcta::stat`, `gcta::linalg`, `gcta::backend_cpu`, `gcta::analysis_<family>`, `gcta::workflows`, `gcta::cli`) exist for consumers outside the source tree.

Project-owned libraries, `gcta64` and the test executables enable `-Wshadow` through `gcta_enable_project_warnings`; third-party dependencies stay exempt. Unit tests are registered with `gcta_add_unit_test` and regression scripts with `gcta_add_regression_test` in `tests/CMakeLists.txt`; never reorder `target_link_libraries` argument lists. Focused tests link module archives, and static archives pull only the members a test references, so a focused test does not build or link unrelated module code.

The Linux install rule sets `gcta64`'s install RPATH directly on the target. It contains `$ORIGIN/../lib` and external link directories, including the configured MKL path. `cmake/GCTAInstall.cmake` installs the runtime only: the `gcta64` executable plus the existing platform runtime libraries and resources. No static archives are installed (`dcdflib` and the module targets stay build-only), so every platform's `install(TARGETS)` names `RUNTIME` only, which cannot pull an archive. Linux and macOS still create an empty `lib` directory (`install(DIRECTORY DESTINATION lib)`) because `scripts/hpc/build.sh` copies MKL runtime libraries into the installed `usr/lib` and `scripts/mac/build.sh` passes the installed `lib` to dylibbundler; `tests/install_smoke.cmake` fails `install.runtime` if any `*.a`/`*.lib` shows up under the installed `lib`.

## Regression requirements

Run tests after each change:

```sh
cmake --preset release
cmake --build build/Release -j 4
ctest --test-dir build/Release --output-on-failure -j 4
```

`cmake --preset release|coverage|sanitizer` configures `build/Release`, `build/Coverage` and `build/Sanitizer` respectively, taking `MKL_DIR` and `GCTA_LEGACY_REFERENCE` from the environment. `tests/run_coverage.sh` and `tests/run_sanitizer.sh` configure their default build directories through the same `coverage` and `sanitizer` presets, so script-driven and manual configurations cannot drift; a positional BUILD directory argument still configures explicitly.

For a clean validation build, configure a separate Release directory and run the same tests plus `install.runtime`. The full gate additionally consists of:

- `tests/run_coverage.sh`: the complete suite under gcov instrumentation; fails below 90% total line coverage, below 90% line coverage in any source file, or below 70% branch coverage (compiler-generated exception edges excluded).
- `tests/run_sanitizer.sh`: the integration tests under AddressSanitizer, UndefinedBehaviorSanitizer and LeakSanitizer.
- `cli.legacy.differential`: the legacy CLI against the pinned reference binary, configured with `GCTA_LEGACY_REFERENCE`; artifacts must match byte-for-byte without normalization.
- `style.audit`: `clang-format`, `ruff`, include-group order, `#pragma` rules and the naming rules in `docs/development/naming.md`.

### Differential reference binary

The reference binary is built from commit `2357c4a` (Release, Linux x86-64, GCC 16.2) and lives outside the repository and outside `/tmp`, which is a tmpfs that is wiped on reboot:

```text
/home/kai/.cache/gcta-reference-2357c4a/gcta64
sha256 e0093ccbae36a23dcbf436d03616ca2eac4643170992db96e9bc887203ac46cc
```

It was rebuilt on 2026-12-03 after a reboot deleted the previous copy (sha256 `b2fbbaec...`). The hashes differ only because the binary embeds its build timestamp, so a bit-identical rebuild is impossible; the rebuilt binary reproduced all 58 differential scenarios byte-for-byte against the then-current code before it was adopted. To rebuild it, check out `2357c4a` in a separate worktree, configure with `-DGCTA_BUILD_TESTING=OFF`, build the `gcta64` target and confirm that the differential suite passes. Do not replace it with a binary from any other commit.

The reference must resolve the host `libz` at run time: the commit `2357c4a` build bundles the CPM-fetched zlib through its RUNPATH, whose deflate output differs from the host library's, so a rebuilt reference has to be compared with the differential suite while its `_deps/zlib-build` directory is absent (or stripped from its RUNPATH). The current build links the host `libz` on Unix for the same reason.

When migrating a workflow:

1. Add regression tests against the legacy implementation first. Use independent numerical oracles where practical; exit-code-only tests are insufficient for statistical code.
2. Cover primary outputs, errors, exit status, input subsets, and 1/4-thread agreement. Every source file must stay above the per-file coverage floor, so cover the error and edge paths of new code as well.
3. Move the implementation without changing formulas or output formats, then compare v1/v2 results while both paths exist.
4. Confirm that tests enter the intended v2 path rather than silently falling back to the legacy dispatcher.
5. Delete the legacy implementation in a separate commit only after compatibility is established. Do not rewrite baselines to hide differences.

Deterministic binary outputs should match byte-for-byte. Text results should be compared at their written precision, with documented handling for known nondeterministic fields.

Correctness tests are independent and parallel: each test writes only to its own work directory (`tests/output/<test name>` under the build directory) and never to a shared path, so the gates run `ctest -j8`. Performance measurements (`tests/benchmark`) must never run in parallel with other work. Passed tests have their outputs removed at the end of a gate (`tests/clean_test_output.py`, also available as the `test-output-clean` target); failed tests keep theirs.

## Deferred known issues

The general list of open defects and preserved legacy quirks is in [Known issues](known_issues.md). The item below is kept with its full reproduction recipe because it needs a decision about third-party code.

### PgenReader 64-byte leak

Deferred by the user on 2026-11-18; do not suppress the leak report or patch `third_party/` without permission.

LeakSanitizer reports a 64-byte allocation from `third_party/Pgenlib/PgenReader.cpp:131` in `PgenReader::Load()`. The allocation is held by the local `pgfi_alloc` pointer, while `PgenReader::Close()` has no access to that pointer and cannot release it safely through the existing public interface. Resolving the issue requires permission to patch or update the third-party reader, or approval to redesign the first-party genotype reader.

The current reproduction log is `/tmp/opencode/pgenreader-current-lsan.log`. To reproduce in the configured Linux sanitizer environment:

```sh
cmake --build build/Sanitizer --target gcta64
env LD_PRELOAD="$(gcc -print-file-name=libasan.so.8)" \
    ASAN_OPTIONS='detect_leaks=1:halt_on_error=1' \
    build/Sanitizer/gcta64 \
    --bfile tests/data/gcta_legacy/toy \
    --freq \
    --out /tmp/gcta-pgenreader-leak \
    --thread-num 1
```

The analysis itself completes, after which LeakSanitizer reports `64 byte(s) leaked in 1 allocation(s)` with `PgenReader::Load()` in the allocation stack.
