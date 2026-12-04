#pragma once

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

namespace reml_environment {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

// Row i of every member is the sample at keep[i]. The quantitative matrix
// keeps its declared column order. Every categorical matrix is the full
// indicator matrix over that factor's sorted distinct labels, so column 0
// is the level that reml_design later drops as the fixed-effect reference.
template <typename Scalar>
struct Factors {
    Matrix<Scalar> quantitative_;
    std::vector<Matrix<Scalar>> categorical_;
};

// Builds both environment factor sets from the raw records, exactly as
// fit_reml did before the fixed-effect design was constructed.
//
// The quantitative matrix is resized without zero initialization: a row
// with no record keeps whatever memory it was given, so the caller must
// supply a record for every retained sample. Records whose ID is absent
// from id_rows are skipped, and values are converted with atof, so a
// numeric prefix is accepted.
//
// Every categorical level list is resized with default empty strings, so a
// sample without a record, or a record whose level is empty, keeps the
// empty level. That level sorts first and becomes the omitted reference.
// Records whose ID is absent from id_rows are skipped. The too-many-classes
// and single-class errors carry their environmental-factor wording.
template <typename Scalar>
Factors<Scalar> align_factors(
    int sample_count,
    const std::map<std::string, int>& id_rows,
    bool has_quantitative, int quantitative_count,
    const std::vector<std::string>& quantitative_ids,
    const std::vector<std::vector<std::string>>& quantitative_values,
    bool has_categorical, int categorical_count,
    const std::vector<std::string>& categorical_ids,
    const std::vector<std::vector<std::string>>& categorical_values);

// Writes the interaction slots that start at grm_count: every quantitative
// factor first, then every categorical one, with the GRM index varying
// fastest. Each slot is the Hadamard product of its base matrix with
// factor * factor'. With no GRM nothing is written, though the factors
// still enter the fixed-effect design. The base matrices in the first
// grm_count slots and the trailing residual matrix are never touched.
template <typename Scalar>
void append_interactions(std::vector<Matrix<Scalar>>& components, int grm_count,
                         const Factors<Scalar>& factors);

// Returns the variance-component slots in legacy order: one slot per GRM,
// then each quantitative environment factor with the GRM index varying
// fastest, then each categorical environment factor in the same order,
// and finally the residual slot. The indices are consecutive.
std::vector<int> component_indices(int grm_count,
                                   int quantitative_environment_count,
                                   int categorical_environment_count);

extern template Factors<float> align_factors<float>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&);
extern template Factors<double> align_factors<double>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&);

extern template void append_interactions<float>(
    std::vector<Matrix<float>>&, int, const Factors<float>&);
extern template void append_interactions<double>(
    std::vector<Matrix<double>>&, int, const Factors<double>&);
} // namespace reml_environment
