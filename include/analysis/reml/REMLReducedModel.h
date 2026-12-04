#pragma once

#include "analysis/reml/REMLOptimizer.h"

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace reml_reduced_model {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

// Inputs of the reduced-model likelihood. component_indices is the full
// model (legacy _r_indx); reduced_component_indices_ is the model actually
// fitted (legacy _r_indx_drop). Both may skip positions, and variable_names_
// is indexed by the component index.
template <typename Scalar>
struct Input {
    const std::vector<Matrix<Scalar>>& components_;
    const std::vector<int>& component_indices_;
    const std::vector<int>& reduced_component_indices_;
    const Matrix<Scalar>& covariates_;
    const Vector<Scalar>& phenotype_;
    const std::vector<std::string>& variable_names_;
    double phenotypic_variance_;
    bool no_constraint_;
};

struct Result {
    double log_likelihood_ = 0.0;
    int method_ = 0;
    bool information_not_invertible_ = false;
};

// Resolves the --reml-lrt drop list against the full model. Each entry is a
// one-based position among the fitted genetic components, so it addresses
// the full index list rather than the component values. drop is sorted and
// deduplicated in place, and the returned list removes those positions in
// descending order; full_indices is not modified.
std::vector<int> select_components(const std::vector<int>& full_indices,
                                   std::vector<int>& drop);

// Starts from the equal-variance default of the reduced model and returns
// its restricted log likelihood and the driver's live state. inverse_v and
// projection are the legacy _Vi and _P slots; the driver rewrites them. A
// full model with a single component returns before touching any of them.
template <typename Scalar>
Result evaluate(const Input<Scalar>& input,
                const reml_optimizer::UnivariateOptions& options,
                Matrix<Scalar>& inverse_v, Matrix<Scalar>& projection);

extern template Result evaluate<float>(const Input<float>&,
                                       const reml_optimizer::UnivariateOptions&, Matrix<float>&, Matrix<float>&);
extern template Result evaluate<double>(const Input<double>&,
                                        const reml_optimizer::UnivariateOptions&, Matrix<double>&, Matrix<double>&);
} // namespace reml_reduced_model
