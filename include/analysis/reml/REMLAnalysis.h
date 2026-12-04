#pragma once

#include "analysis/reml/REMLInversion.h"
#include "analysis/reml/REMLReport.h"

#include "analysis/grm/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <string>
#include <vector>

namespace reml_analysis {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
template <typename Scalar>
using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
template <typename Scalar>
using Components = SparseComponentVector<Scalar>;

// The post-fit orchestration of one legacy gcta::reml call. components_ is
// the dense legacy _A, used by the univariate fit, the reduced model, and
// cross-validation; components_sparse_ is the legacy _Asp, used by the
// bivariate and within-family fits and by their random effects.
// component_indices_ is the full _r_indx order and may skip positions;
// reduced_component_indices_ is the legacy _r_indx_drop. phenotypic_variance_ is
// _y_Ssq, which is recomputed only for a univariate fit. The live slots
// inverse_v_, projection_, method_, information_not_invertible_, v_inverse_method_,
// components_sparse_, original_components_sparse_, previous_layout_,
// fixed_correlation_values_ and fixed_effects are read and written in the
// legacy order.
template <typename Scalar>
struct Input {
    const std::vector<Matrix<Scalar>>& components_;
    const std::vector<int>& component_indices_;
    const std::vector<int>& reduced_component_indices_;
    const Matrix<Scalar>& covariates_;
    const Vector<Scalar>& phenotype_;
    const std::vector<std::string>& variable_names_;
    const std::vector<std::string>& heritability_names_;
    int sample_count_;
    double& phenotypic_variance_;
    double second_phenotypic_variance_;
    const std::vector<double>& prior_proportions_;
    const std::vector<double>& prior_variances_;
    bool bivariate_;
    bool within_family_;
    bool ignore_residual_covariance_;
    bool no_correlation_constraint_;
    int max_iterations_;
    bool fixed_variance_;
    bool force_converge_;
    bool no_converge_;
    bool allow_constrained_run_;
    reml_inversion::Policy inversion_;
    Matrix<Scalar>& inverse_v_;
    Matrix<Scalar>& projection_;
    int& method_;
    bool& information_not_invertible_;
    int& v_inverse_method_;
    Components<Scalar>& components_sparse_;
    Components<Scalar>& original_components_sparse_;
    const std::vector<std::vector<int>>& layout_;
    std::vector<std::vector<int>>& previous_layout_;
    std::vector<double>& fixed_correlation_values_;
    bool predict_random_effects_;
    bool estimate_fixed_effects_;
    bool estimate_fixed_effect_variance_;
    bool no_constraint_;
    bool no_likelihood_ratio_test_;
    bool association_only_;
    bool cross_validation_;
    Vector<Scalar>& fixed_effects_;
    reml_report::CaseControl trait1_;
    reml_report::CaseControl trait2_;
    const std::vector<std::string>& family_ids_;
    const std::vector<std::string>& individual_ids_;
    const std::vector<int>& keep_;
    std::string output_prefix_;
};

// The variance is always the full-model estimate, even when the reduced or
// fixed-correlation model moved the live inverse V and projection.
template <typename Scalar>
struct Result {
    Vector<Scalar> variance_;
};

// Fits the full model, then the reduced and fixed-correlation models in the
// legacy order, and writes the requested report and individual effect
// files. An association-only run stops after the requested likelihood
// evaluations and returns the full-fit variance without touching any file.
template <typename Scalar>
Result<Scalar> run(const Input<Scalar>& input);

extern template Result<float> run<float>(const Input<float>&);
extern template Result<double> run<double>(const Input<double>&);
} // namespace reml_analysis
