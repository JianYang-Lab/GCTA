#pragma once

#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLInversion.h"
#include "analysis/reml/WithinFamilyREML.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <string>
#include <vector>

namespace reml_optimizer {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

// The sum is evaluated left to right as (logdet_covariates + logdet_variance)
// + projected_phenotype; the grouping is part of the legacy result.
double restricted_log_likelihood(double logdet_covariates, double logdet_variance,
                                 double projected_phenotype);

// Twice the difference, clamped to zero only when the result is negative so
// that an exact or signed-zero difference is preserved.
double nonnegative_likelihood_ratio(double full_log_likelihood, double reduced_log_likelihood);

// Relative change in the variance components and the log-likelihood change
// must both satisfy their legacy strict thresholds.
template <typename Scalar>
bool has_converged(const Vector<Scalar>& current, const Vector<Scalar>& previous,
                   double dlog_l);

// Inputs of the univariate driver. Components are referenced by
// component_indices, which is the legacy _r_indx order and may skip
// positions; variable_names_ is indexed by the component index.
template <typename Scalar>
struct UnivariateInput {
    const std::vector<Matrix<Scalar>>& components_;
    const std::vector<int>& component_indices_;
    const Matrix<Scalar>& covariates_;
    const Vector<Scalar>& phenotype_;
    const std::vector<std::string>& variable_names_;
    double phenotypic_variance_;
    bool prior_variance_;
    bool no_constraint_;
};

struct UnivariateOptions {
    int method_ = 0;
    int max_iterations_ = 0;
    bool fixed_variance_ = false;
    bool force_converge_ = false;
    bool no_converge_ = false;
    bool allow_constrained_run_ = false;
    // Live state carried between driver calls, as _reml_AI_not_invertible is.
    bool information_not_invertible_ = false;
    reml_inversion::Policy inversion_;
};

// Inputs of the bivariate driver. The components are live: the
// fixed-correlation update rewrites them before every V build. layout_ is
// the current (possibly covariance-reduced) layout_, while original_layout_
// and original_components_ describe the model before the covariance was
// removed. v_inverse_method_ is the live _V_inv_mtd state.
template <typename Scalar>
struct BivariateInput {
    bivariate_reml::Components<Scalar>& components_;
    const std::vector<int>& component_indices_;
    const bivariate_reml::CorrelationLayout& layout_;
    const Matrix<Scalar>& covariates_;
    const Vector<Scalar>& phenotype_;
    const std::vector<std::string>& variable_names_;
    double phenotypic_variance_;
    bool prior_variance_;
    bool no_constraint_;
    bool ignore_residual_covariance_;
    bool no_correlation_constraint_;
    bool fixed_correlation_;
    const bivariate_reml::CorrelationLayout& original_layout_;
    const std::vector<double>& fixed_correlation_values_;
    const bivariate_reml::Components<Scalar>& original_components_;
    int& v_inverse_method_;
};

// Inputs of the within-family driver. components_ holds the sparse GRMs in
// the legacy _r_indx order; phenotypic_variance_ is _y_Ssq.
template <typename Scalar>
struct WithinFamilyInput {
    const within_family_reml::Components<Scalar>& components_;
    const std::vector<int>& component_indices_;
    const Matrix<Scalar>& covariates_;
    const Vector<Scalar>& phenotype_;
    const std::vector<std::string>& variable_names_;
    double phenotypic_variance_;
    bool prior_variance_;
    bool no_constraint_;
};

struct UnivariateResult {
    double log_likelihood_ = -1e20;
    int method_ = 0;
    bool information_not_invertible_ = false;
};

// Runs the legacy univariate iteration loop. The caller supplies the live
// inverse V, projection and phenotype projection slots; inverse_vx is Vi X
// and inverse_xt_vx is the inverse of X' Vi X, as the legacy calcu_P leaves
// them. The failure rollback deliberately leaves the projection untouched.
template <typename Scalar>
UnivariateResult run_univariate(const UnivariateInput<Scalar>& input,
                                const UnivariateOptions& options,
                                Matrix<Scalar>& inverse_v,
                                Matrix<Scalar>& projection,
                                Matrix<Scalar>& inverse_vx,
                                Matrix<Scalar>& inverse_xt_vx,
                                Matrix<Scalar>& information,
                                Vector<Scalar>& py,
                                Vector<Scalar>& variance);

// Runs the same legacy iteration loop on the sparse bivariate components.
// The fixed-correlation update, V inversion, variance and correlation
// constraints differ from the univariate driver; every other state
// transition is shared.
template <typename Scalar>
UnivariateResult run_bivariate(const BivariateInput<Scalar>& input,
                               const UnivariateOptions& options,
                               Matrix<Scalar>& inverse_v,
                               Matrix<Scalar>& projection,
                               Matrix<Scalar>& inverse_vx,
                               Matrix<Scalar>& inverse_xt_vx,
                               Matrix<Scalar>& information,
                               Vector<Scalar>& py,
                               Vector<Scalar>& variance);

// Runs the same legacy iteration loop on the sparse within-family
// components. V is inverted by within_family_reml and the univariate variance
// constraint is used; there is no correlation constraint.
template <typename Scalar>
UnivariateResult run_within_family(const WithinFamilyInput<Scalar>& input,
                                   const UnivariateOptions& options,
                                   Matrix<Scalar>& inverse_v,
                                   Matrix<Scalar>& projection,
                                   Matrix<Scalar>& inverse_vx,
                                   Matrix<Scalar>& inverse_xt_vx,
                                   Matrix<Scalar>& information,
                                   Vector<Scalar>& py,
                                   Vector<Scalar>& variance);

extern template bool has_converged<float>(const Vector<float>&, const Vector<float>&,
                                          double);
extern template bool has_converged<double>(const Vector<double>&, const Vector<double>&,
                                           double);

extern template UnivariateResult run_univariate<float>(const UnivariateInput<float>&,
                                                       const UnivariateOptions&, Matrix<float>&, Matrix<float>&, Matrix<float>&,
                                                       Matrix<float>&, Matrix<float>&, Vector<float>&, Vector<float>&);
extern template UnivariateResult run_univariate<double>(const UnivariateInput<double>&,
                                                        const UnivariateOptions&, Matrix<double>&, Matrix<double>&, Matrix<double>&,
                                                        Matrix<double>&, Matrix<double>&, Vector<double>&, Vector<double>&);

extern template UnivariateResult run_bivariate<float>(const BivariateInput<float>&,
                                                      const UnivariateOptions&, Matrix<float>&, Matrix<float>&, Matrix<float>&,
                                                      Matrix<float>&, Matrix<float>&, Vector<float>&, Vector<float>&);
extern template UnivariateResult run_bivariate<double>(const BivariateInput<double>&,
                                                       const UnivariateOptions&, Matrix<double>&, Matrix<double>&, Matrix<double>&,
                                                       Matrix<double>&, Matrix<double>&, Vector<double>&, Vector<double>&);

extern template UnivariateResult run_within_family<float>(
    const WithinFamilyInput<float>&, const UnivariateOptions&, Matrix<float>&,
    Matrix<float>&, Matrix<float>&, Matrix<float>&, Matrix<float>&,
    Vector<float>&, Vector<float>&);
extern template UnivariateResult run_within_family<double>(
    const WithinFamilyInput<double>&, const UnivariateOptions&, Matrix<double>&,
    Matrix<double>&, Matrix<double>&, Matrix<double>&, Matrix<double>&,
    Vector<double>&, Vector<double>&);
} // namespace reml_optimizer
