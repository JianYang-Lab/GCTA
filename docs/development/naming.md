# Naming conventions

The project uses the STL/Boost spelling style: everything that names a value
or a function is lower snake case, types are upper camel case, and macros and
constants are upper case. The rules apply to new and renamed project-owned
code. Third-party declarations and the legacy exceptions named below keep their
existing spelling; a rename must leave behavior byte-identical.

`tests/audit_style.py` (`ctest -R style.audit`) checks the automatable subset
described in [Where the rules live](#where-the-rules-live), and the root
`.clang-tidy` provides the identifier checks for editors and reviewers.

## Rules

| Object | Style | Examples |
|---|---|---|
| Functions, methods, free functions | `lower_snake_case` | `read_ld_target_snps`, `make_marker_x` |
| Variables and parameters | `lower_snake_case`, abbreviations lowercase too | `num_snps`, `ld_score`, `kept_id`, `ref_allele_file` |
| Data members | `lower_snake_case_` with a trailing underscore | `sample_count_`, `window_size_` |
| Local variables and parameters | never end with an underscore; the suffix belongs to data members | `sample_count`, not `sample_count_` |
| Types (classes, structs, enums, `using` aliases) | `UpperCamelCase` | `GenotypeData`, `FastFAM`, `EigenVector` |
| Enum constants | `UpperCamelCase`, distinct from upper-case macros | `CojoAction::Select`, `Logger::Type::Info` |
| Macros and `constexpr` constants | `UPPER_CASE` | `GCTA_VERSION`, `MARKERS_PER_BLOCK` |
| Namespaces | lowercase | `cli`, `reml_analysis`, `genotype_matrix` |
| Files that define a class | `UpperCamelCase`, matching the class | `GenotypeData.cpp`, `FastFAM.h` |
| Function/macro-only headers under `infra/` | lowercase snake_case | `string_utils.h`, `numeric_backend.h` |
| Header extensions | `.h` for an interface, including when its implementation has another filename; `.hpp` for fully header-only or template definitions | `GenotypeData.h` (also completed by `GenotypeGRM.cpp`, `GenotypeMKL.cpp` and `GenotypeSummary.cpp`), `AsyncBuffer.hpp` |
| C files, `main.cpp`, tests | lowercase; tests are `snake_case_test.cpp` | `main.cpp`, `reml_report_test.cpp` |
| CMake module targets | `gcta_` + the architecture layer; analysis families are `gcta_analysis_<family>` | `gcta_infra`, `gcta_data`, `gcta_analysis_reml` |
| CMake legacy per-source targets | the file stem, lowercased (the six preserved exceptions only) | `genotypedata`, `genotypesummary` |

### Meaning over brevity

- `i`, `j`, `k` are plain loop counters only. New code adds no other
  single-letter names and no `temp`/`tmp`; the style audit rejects tracked
  occurrences.
- Formula letters are not identifiers: keep the formula in a comment and name
  the value by role (`conditional_beta`, `joint_pval`, `variance_genetic`).
- Do not use `using namespace` or `using std::`/`using Eigen::`/`using boost::`
  declarations; write `std::string`, `Eigen::MatrixXd` and so on.
- Loop indices: `std::size_t` for standard containers, `Eigen::Index` for Eigen
  bounds, otherwise `int` against a named hoisted count, never a cast in the loop
  condition and never `int` against `.size()`.
- Names that are already meaningful are not restyled merely for symmetry.

## Approved abbreviations

For new and renamed code, use one spelling per concept; short words (`size`,
`count`, `value`, `mean`, `name`, `index`) stay whole. Existing legacy spelling
(`p_value`, `h2`) remains until that path is replaced; no bulk rename for
symmetry.

| Concept | Use in new code | Avoid in new code |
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

- `tests/audit_style.py`: automated formatting/lint, include groups,
  `#pragma once`, OpenMP alignment, temporary-name and declaration checks,
  file names, the platform-macro rule and the ban on preprocessor conditionals
  in C/C++-suffixed test files (`.c`, `.cc`, `.cpp`, `.h`, `.hpp`). It does not
  enforce the full case table above.
- The root `.clang-tidy` (`readability-identifier-naming`) is the editor and
  reviewer check for namespaces, types, functions, enum constants, locals,
  parameters, data-member case and the trailing underscore. It excludes
  third-party headers and preserves the legacy `Logger::Log`/`Logger::GetLogger`
  API, the architecture-detecting `GCTA_ARCH_*`/`GCTA_CPU_*` macros and the ABI
  interposition symbol in `tests/platform/linux/random_device_determinism.cpp`.
  Verify a translation unit with `clang-tidy -p build/Release <file.cpp>`; it
  must report no naming findings. It does not check file names or include
  order, so the two checks are complementary rather than identical.
- Python files follow the same snake_case convention, formatted and linted by
  `ruff` with the root `ruff.toml`.
