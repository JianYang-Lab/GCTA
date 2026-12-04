#pragma once

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

namespace reml_design {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

// Columns follow the sorted distinct labels, so column 0 is the reference
// level that the fixed-effect design leaves out. Stable sorting keeps
// repeated labels in input order before deduplication.
template <typename Scalar>
Matrix<Scalar> coefficient_matrix(const std::vector<std::string>& labels,
                                  const std::string& too_many_classes,
                                  const std::string& single_class);

template <typename Scalar>
struct Design {
    Matrix<Scalar> matrix_;
    int column_count_ = 0;
};

// Fixed effects are ordered intercept, quantitative covariates, discrete
// dummy columns, quantitative environment, then environment dummy columns.
// Every discrete and environment factor drops its first sorted level; the
// quantitative environment matrix is copied whole.
//
// A sample without a quantitative covariate record leaves its row of that
// column uninitialized, exactly as the legacy design did; callers must
// cover every row before reading the design. A missing discrete covariate
// record instead keeps the default empty-string level, which then sorts
// first and becomes the omitted reference level.
template <typename Scalar>
Design<Scalar> construct_design(
    int sample_count,
    const std::map<std::string, int>& id_map,
    bool has_quantitative_covariates, int quantitative_covariate_count,
    const std::vector<std::string>& quantitative_covariate_ids,
    const std::vector<std::vector<std::string>>& quantitative_covariates,
    bool has_discrete_covariates, int discrete_covariate_count,
    const std::vector<std::string>& discrete_covariate_ids,
    const std::vector<std::vector<std::string>>& discrete_covariates,
    const std::vector<Matrix<Scalar>>& environment_factors,
    const Matrix<Scalar>& quantitative_environment);

extern template Matrix<float> coefficient_matrix<float>(
    const std::vector<std::string>&, const std::string&, const std::string&);
extern template Matrix<double> coefficient_matrix<double>(
    const std::vector<std::string>&, const std::string&, const std::string&);

extern template Design<float> construct_design<float>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::vector<Matrix<float>>&, const Matrix<float>&);
extern template Design<double> construct_design<double>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::vector<Matrix<double>>&, const Matrix<double>&);
} // namespace reml_design
