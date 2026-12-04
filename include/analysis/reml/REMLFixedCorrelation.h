#pragma once

#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLOptimizer.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <string>
#include <vector>

namespace reml_fixed_correlation {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
template <typename Scalar>
using Sparse = bivariate_reml::Sparse<Scalar>;
template <typename Scalar>
using Components = bivariate_reml::Components<Scalar>;

// Inputs of the fixed-correlation likelihood. fixed_correlation_values_ is
// truncated in place to at most one value per genetic component, which the
// caller observes. layout_ and component_indices describe the full model and
// are never written back; the covariance-reduced model is derived locally.
// components is the live legacy _Asp, rewritten by the fixed-correlation
// update; original_components_ is the saved _Asp_prev and stays untouched.
// previous_variance_ and v_inverse_method_ are the live legacy prev_varcmp and
// _V_inv_mtd.
template <typename Scalar>
struct Input {
    std::vector<double>& fixed_correlation_values_;
    const bivariate_reml::CorrelationLayout& layout_;
    const std::vector<int>& component_indices_;
    const Vector<Scalar>& previous_variance_;
    Components<Scalar>& components_;
    const Components<Scalar>& original_components_;
    const Matrix<Scalar>& covariates_;
    const Vector<Scalar>& phenotype_;
    const std::vector<std::string>& variable_names_;
    double phenotypic_variance_;
    bool no_constraint_;
    bool ignore_residual_covariance_;
    bool no_correlation_constraint_;
    int& v_inverse_method_;
};

struct Result {
    double log_likelihood_ = -1e20;
    int method_ = 0;
    bool information_not_invertible_ = false;
};

// Builds the covariance-reduced model, starts it from the absolute values
// of previous_variance_ (0.1 when below 1e-30), and runs the bivariate
// driver without prior variance. inverse_v and projection are the legacy
// _Vi and _P slots, which the driver rewrites.
template <typename Scalar>
Result evaluate(const Input<Scalar>& input,
                const reml_optimizer::UnivariateOptions& options,
                Matrix<Scalar>& inverse_v, Matrix<Scalar>& projection);

extern template Result evaluate<float>(const Input<float>&,
                                       const reml_optimizer::UnivariateOptions&, Matrix<float>&, Matrix<float>&);
extern template Result evaluate<double>(const Input<double>&,
                                        const reml_optimizer::UnivariateOptions&, Matrix<double>&, Matrix<double>&);
} // namespace reml_fixed_correlation
