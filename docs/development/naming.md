# Naming conventions

The project uses the STL/Boost spelling style: everything that names a value
or a function is lower snake case, types are upper camel case, and macros and
constants are upper case. The automatable rules are checked by
`tests/audit_style.py` (`ctest -R style.audit`) and the root `.clang-tidy`.
`AGENTS.md` is the short entry point for build, verification and the links to
these pages.

Project-owned identifiers follow this style. Third-party declarations and the
explicit compatibility exceptions listed below keep their external names;
every project rename must keep behavior byte-identical.

## Rules

| Object | Style | Examples |
|---|---|---|
| Functions, methods, free functions | `lower_snake_case` | `read_ld_target_snps`, `register_option`, `make_marker_x` |
| Variables and parameters | `lower_snake_case`, abbreviations lowercase too | `num_snps`, `ld_score`, `kept_id`, `ref_allele_file` |
| Data members | `lower_snake_case_` with a trailing underscore | `sample_count_`, `window_size_` |
| Local variables and parameters | never end with an underscore; the suffix belongs to data members | `sample_count`, not `sample_count_` |
| Types (classes, structs, enums, `using` aliases) | `UpperCamelCase` | `GenotypeData`, `FastFAM`, `EigenVector` |
| Enum constants | `UpperCamelCase`, distinct from upper-case macros | `OptionValueKind::Integer`, `Logger::Type::Info` |
| Macros and `constexpr` constants | `UPPER_CASE` | `GCTA_VERSION`, `MARKERS_PER_BLOCK` |
| Namespaces | lowercase | `cli`, `reml_analysis`, `genotype_matrix` |
| Files that define a class | `UpperCamelCase`, matching the class | `GenotypeData.cpp`, `FastFAM.h` |
| Function/macro-only headers under `infra/` | lowercase snake_case | `string_utils.h`, `numeric_backend.h` |
| Header extensions | `.h` when a matching `.cpp` exists, `.hpp` for header-only headers | `file_utils.h`, `aligned_memory.hpp` |
| C files, `main.cpp`, tests | lowercase; tests are `snake_case_test.cpp` | `main.cpp`, `reml_report_test.cpp` |
| CMake module targets | `gcta_` + the architecture layer; analysis families are `gcta_analysis_<family>` | `gcta_infra`, `gcta_data`, `gcta_analysis_reml` |
| CMake legacy per-source targets | the file stem, lowercased (the seven preserved exceptions only) | `genotypedata`, `optionfile` |

### Meaning over brevity

- `i`, `j`, `k` are used only as plain loop counters. No other single-letter
  names, and no `temp`/`tmp` names.
- Mathematical formula letters are not identifiers: keep the formula in a
  comment and name the value by its role (`conditional_beta`, `joint_pval`,
  `variance_genetic`, `grammar_gamma`).
- Do not use `using namespace` or `using std::`/`using Eigen::`/`using boost::`
  declarations; write `std::string`, `Eigen::MatrixXd` and so on.
- Loop indices are `std::size_t` when they only address standard containers and
  `Eigen::Index` when a bound comes from Eigen; otherwise keep `int` and compare
  it against a named count hoisted before the loop
  (`const int num_values = static_cast<int>(values.size());`), never a cast
  inside a loop condition and never an `int` compared with `.size()` directly.
- Names that are already meaningful are not restyled merely for symmetry.

## Approved abbreviations

Use exactly one spelling per concept. Short words (`size`, `count`, `value`,
`mean`, `name`, `index`) stay whole words; abbreviations are for long or
domain-specific terms.

| Concept | Use | Do not use |
|---|---|---|
| number of X | `num_xxx` (`num_snps`, `num_indi`) | `n_xxx`, `count_of_xxx` |
| counter or accumulated count | `cnt` (`snp_cnt`) | `ct`, `counter` |
| index / position | `idx` / `pos` | `indx`, `index_of_xxx` |
| phenotype | `pheno` | `phenotype`, `phenoVec` |
| genotype | `geno` | `genotype_values` as a type name |
| individual | `indi` | `individual`, `subject` |
| marker | `snp` (the `Marker` class name stays) | `marker_count` as a concept name is fine |
| covariate / environmental factor | `covar` / `envir` | `covariates`, `environment` |
| frequency, allele frequency | `freq` | `af`, `AFA1` |
| p-value / standard error / standard deviation | `pval` / `se` / `sd` | `p`, `p_value` |
| variance / covariance | `var` / `cov` | `Vg`, `VG`, `Vc` |
| heritability | `hsq` | `h2` |
| LD / GRM / MAF | `ld` / `grm` / `maf` | `LD`, `GRM`, `MAF` (type names may stay) |
| reference / alternative allele | `ref` / `alt` | `reference_allele` |
| first / second allele | `a1` / `a2` in formulas, `allele1` / `allele2` in record fields | `A1`, `A2`, `ref_A` |
| buffer / iterator / iteration count | `buf` / `iter` | `buffer` in a compound name |
| result / statistic | `res` / `stat` | `result_value` |
| log likelihood / log determinant | `log_likelihood` / `logdet` | `logL`, `end_logL` |
| lower / upper bounds | `min_xxx` / `max_xxx` | `xxx_min` where a field already exists |

Domain-specific abbreviations already used by an option keep the option's name
as a string literal (`--envir`, `--cojo-sblup`, ...); only identifiers follow
this list.

## Where the rules live

- `AGENTS.md`: the entry point (build, gates, and the links to these pages).
- `docs/development/dev.md`: module boundaries and verification requirements.
- `docs/development/known_issues.md`: preserved legacy quirks that are not
  subject to these rules.
- `tests/audit_style.py`: the automated checks (naming, member suffix,
  loop-condition casts, include groups, `#pragma once`, OpenMP alignment,
  filename rules).
- The same rules are available to clang-tidy and clangd through the root
  `.clang-tidy` (`readability-identifier-naming`): verify a translation unit
  with `clang-tidy -p build/Release <file.cpp>`; it must report no naming
  findings. The configuration excludes third-party headers and preserves the
  legacy `Logger::Log`/`Logger::GetLogger` API, the platform-detecting
  `GCTA_ARCH_*`/`GCTA_CPU_*` macros, the POSIX compatibility macro in
  `include/infra/aligned_memory.hpp`, the zlib-contrib `gz*` stream types in
  `zfstream.h`, the ABI interposition symbol in
  `tests/random_device_determinism.cpp`, and the deliberate
  `#define private public` test hack in `tests/thread_pool_edges_test.cpp`.
- Python files follow the same snake_case convention, formatted and linted by
  `ruff` with the root `ruff.toml`.
