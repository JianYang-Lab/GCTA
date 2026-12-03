# AGENTS.md

## Style

- `clang-format` with the root `.clang-format` is authoritative for C and C++ sources, headers and tests; run it instead of hand-formatting. `tests/audit_style.py` (`ctest -R style.audit`) enforces formatting, include order, `#pragma` rules and the naming rules below.
- Use `infra` for infrastructure directory names and include paths. Do not add new `infrastructure/` paths.
- Keep source files under `src/` and public headers under the corresponding `include/` module directory (`analysis/`, `cli/`, `individual/`, `summary/`, `infra/`).
- Analysis sources are grouped by analysis family under `src/analysis/` and `include/analysis/`: `reml`, `he`, `grm`, `mlma`, `fastgwa`, `cojo`, `fastbat`, `ld`, `pca`, `population`, `mendelian_randomization`, `eqtl`, `simulation`, `stat`.
- Files that define a class are named after it in UpperCamelCase; function- and macro-only headers under `infra/` use lowercase snake_case; header-only headers use `.hpp`, headers with a matching `.cpp` use `.h`; C files, `main.cpp` and tests stay lowercase.
- Data members end with an underscore (`sample_count_`). The underscore suffix is reserved for data members; local variables and parameters never end with an underscore. Do not use `using namespace` or `using std::`, `using Eigen::` or `using boost::` declarations: write `std::string`, `Eigen::MatrixXd`, and so on. `using X = ...` type aliases are fine.
- Use `#pragma once` for header guards. Indent every `#pragma omp` line exactly like the statement it applies to, and leave no trailing whitespace.
- Name for meaning, not brevity: keep `i`, `j` and `k` only as plain loop counters, and avoid `temp`/`tmp` and other single-letter names. The accepted abbreviations are `idx`, `cnt`, `num`, `indi`, `snp`, `pval`, `se`, `beta`, `freq`, `hsq`, `var`, `sd`, `ld`, `grm` and `maf`. Mathematical formula letters are not used as identifiers; keep the formula in a comment instead.
- Loop indices are `std::size_t` when they only address standard containers and `Eigen::Index` when a bound comes from Eigen (`.size()`, `.rows()`, `.cols()` return the signed `Index`); otherwise keep `int` and compare it against a named count hoisted before the loop (`const int numValues = static_cast<int>(values.size());`). Never leave a `static_cast` inside a loop condition, and never compare an `int` with `.size()` directly. Project-owned targets compile with `-Wsign-compare`.
- Include what you use. Group includes in this order, with exactly one blank line between groups:
  1. The current module's own header.
  2. `analysis/` headers.
  3. `cli/` headers.
  4. `individual/` headers.
  5. `summary/` headers.
  6. `infra/` headers.
  7. Third-party headers such as Eigen, Boost, zlib, and MKL.
  8. C and C++ standard-library headers.
- `infra/numeric_backend.h` and `infra/fortran_blas.h` are the only headers allowed before the file's own header; they select the MKL BLAS/LAPACK interface before Eigen.
- Within each group, keep includes in lexicographic order when practical. Do not merge unrelated include blocks or move includes across conditional-compilation boundaries.
- Python is formatted and linted with `ruff` using the root `ruff.toml`; run `ruff format` and `ruff check` on every Python file you touch.
- CMake uses lowercase command names and 4-space indentation. Unit tests use the `gcta_add_unit_test` and `gcta_link_math` helpers and regression tests use `gcta_add_regression_test`, all defined in `tests/CMakeLists.txt`; never reorder `target_link_libraries` argument lists.
- Project-owned targets enable `-Wshadow` and `-Wsign-compare` without `-Werror` through `gcta_enable_project_warnings`; third-party dependencies stay exempt.

Example:

```cpp
#include "analysis/eqtl/ECOJO.h"
#include "analysis/stat/StatLib.h"

#include "individual/Geno.h"

#include "summary/SummaryData.h"

#include "infra/Logger.h"
#include "infra/matrix_inverse.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
```

## Layering

- Legacy command-line flag spellings and the v2 supported-flag list are declared in the authoritative table in `src/cli/LegacyOptionSpec.cpp`; both legacy parsing and v2 tokenization use this table through the `Opaque`/`Any` entries, while module registration and dispatch are unchanged. `src/cli/LegacyOptions.cpp` owns legacy parsing, validation and dispatch through `parseLegacyInvocation`, `validateLegacyInvocation` and `dispatchLegacyInvocation`, and handles the `gcta` sentinel and invalid-option error. `tests/audit_cli_ledger.py` reads the declaration table directly.
- New top-level subcommands are translated by `cli::translateSubcommand` (`src/cli/Subcommand.cpp`) into canonical legacy flags before the ACAT pre-scan: `make-grm` -> `--make-grm`, `greml [options]` -> `--reml [options]`, `greml bivar [trait1 trait2] [options]` -> `--reml-bivar [trait1 trait2] [options]`, `mlma [options]` -> `--mlma [options]`, `mlma loco [options]` -> `--mlma-loco [options]`, `cojo select|joint|cond <snplist>|sblup <lambda>` -> `--cojo-slct|--cojo-joint|--cojo-cond <snplist>|--cojo-sblup <lambda>`, `fastbat gene|set|segment <ma> ...` -> `--fastBAT ...`, `he [options]` -> `--HEreg [options]`, `he bivar [trait1 trait2] [options]` -> `--HEreg-bivar [trait1 trait2] [options]`, `pca [pc-count]` -> `--pca`, `pc-loading <pc-file>` -> `--pc-loading`, `project-loading <pc-file> <pc-count>` -> `--project-loading`, `gwas-adj-pc <pc-file> <list-file>` -> `--pc-loading <pc-file> --gwas-adj-pc <list-file>`, `fst` -> `--fst`, `paa <ancestral-file>` -> `--paa`, `ibc` -> `--ibc`, `blup-snp <indi-blup-file>` -> `--blup-snp`, `ld blocks|prune|score|score-multi|score-region|max-rsq ...` -> `--ld|--ld-pruning|--ld-score|--ld-score-multi|--ld-score-region|--ld-max-rsq ...`, `gsmr <exposure-list> <outcome-list>` -> `--gsmr-file`, `mtcojo <trait-list>` -> `--mtcojo-file`, `ecojo select <ma>|blup <ma> <lambda>` -> `--ecojo-slct|--ecojo-blup ... --ecojo <ma>`, `erm [gz|alg <1|2|3>] <expression-file>` -> `--make-erm|--make-erm-gz|--make-erm-alg ... --efile`, and `simu qt|cc <cases> <controls>` -> `--simu-qt|--simu-cc <cases> <controls>`. Raw `--flag` invocations are passed through unchanged; the subcommand must be `argv[1]`, and option values after it are passed through in order.
- Each legacy analysis is a terminal driver in `src/analysis/` deriving from `individual/GenotypeData` with an `Options` struct and `run()`. It takes over the genotype state with `std::move(*pter_gcta)` and must stay small: shared readers, filters, recoding, GRM and summary-statistics operations belong in `GenotypeData` (`src/individual/GenotypeData.cpp`, `GenotypeGRM.cpp`, `GenotypeMKL.cpp`, `GenotypeSummary.cpp`), not in a driver.
- Statistical and string helpers come from `analysis/stat/Distributions.h`, `analysis/stat/LiabilityScale.h`, `analysis/stat/StatLib.h`, `infra/string_utils.h`, `infra/vector_utils.h`, `infra/file_utils.h`, `infra/random_normal.h` and `infra/ThreadPool.h`.

## Verification

- Legacy CLI behavior must stay byte-identical to the pinned reference binary (`GCTA_LEGACY_REFERENCE`, see `tests/legacy_differential.json`); do not normalize numeric, text or sentinel differences.
- Eigen's MKL backend is selected project-wide through CMake (`EIGEN_USE_MKL_ALL`); do not rely on per-file include order to select it, because weak template instantiations are shared across objects at link time.
- Apply include-only changes consistently to project-owned sources and tests; do not reformat `third_party/`.
- After renaming or reorganizing includes, run a clean Release build and the complete regression suite, including `install.runtime`.
- Do not change statistical logic, baselines, or CLI behavior for naming and formatting changes.
