#pragma once

#include <Eigen/Dense>

#include <vector>

namespace reml_initialization {
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

// Variance components are grouped by trait in analysis order. Univariate
// layouts put every component in trait1_ and leave trait2_ and covariance_
// empty. In both layouts the last trait1_/trait2_ position is the residual
// component, and covariance_ positions are paired with trait1_/trait2_ by
// index.
struct Layout {
    int component_count_ = 0;
    std::vector<int> trait1_;
    std::vector<int> trait2_;
    std::vector<int> covariance_;
};

// Absolute prior variances take precedence over proportional priors, which
// take precedence over the equal-variance default.
template <typename Scalar>
void initialize(const std::vector<double>& prior_variances,
                const std::vector<double>& prior_proportions,
                double trait1_variance,
                double trait2_variance,
                const Layout& layout,
                Vector<Scalar>& varcmp);

extern template void initialize<float>(const std::vector<double>&,
                                       const std::vector<double>&, double, double, const Layout&, Vector<float>&);
extern template void initialize<double>(const std::vector<double>&,
                                        const std::vector<double>&, double, double, const Layout&, Vector<double>&);
} // namespace reml_initialization
