#pragma once

#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLSummary.h"

#include <Eigen/Dense>

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace reml_report {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

// A trait is on the liability scale when it is case-control and a
// prevalence above -1 was supplied. Case proportion and prevalence stay
// separate because the console and file gates use them differently.
struct CaseControl {
    bool is_case_control_ = false;
    double case_proportion_ = 0.0;
    double prevalence_ = -1.0;
};

struct ReducedModel {
    double log_likelihood_ = 0.0;
    std::size_t degrees_of_freedom_ = 0;
};

struct FixedCorrelationModel {
    double log_likelihood_ = 0.0;
    std::vector<double> values_;
};

// Everything the summary report prints or writes. variance_components_,
// information_, fixed_effects and fixed_effect_covariance_ are the legacy
// varcmp, hi, _b and Xt_Vi_X_i; variance_layout_, phenotypic_variance_ and heritability_ are the
// already calculated summary values. bivariate_ is empty for a univariate
// analysis, and variable_names_/heritability_names_ index the same positions as
// the legacy _var_name/_hsq_name.
template <typename Scalar>
struct Input {
    const Vector<Scalar>& variance_components_;
    const Matrix<Scalar>& information_;
    const Vector<Scalar>& fixed_effects_;
    const Matrix<Scalar>& fixed_effect_covariance_;
    reml_summary::VarianceLayout variance_layout_;
    reml_summary::VpEstimates phenotypic_variance_;
    std::vector<reml_summary::Estimate> heritability_;
    std::optional<bivariate_reml::CorrelationLayout> bivariate_;
    const std::vector<std::string>& variable_names_;
    const std::vector<std::string>& heritability_names_;
    CaseControl trait1_;
    CaseControl trait2_;
    bool print_information_ = false;
    double log_likelihood_ = 0.0;
    double likelihood_ratio_ = 0.0;
    std::optional<ReducedModel> reduced_model_;
    std::optional<FixedCorrelationModel> fixed_correlation_model_;
    int sample_count_ = 0;
    bool estimate_fixed_effects_ = false;
    bool estimate_fixed_effect_variance_ = false;
    std::string output_prefix_;
};

// Prints the console summary and writes <output_prefix_>.hsq. Formatting is
// left on the logger and file streams exactly where the legacy code left
// it; nothing is restored on return.
template <typename Scalar>
void write(const Input<Scalar>& input);

extern template void write<float>(const Input<float>&);
extern template void write<double>(const Input<double>&);
} // namespace reml_report
