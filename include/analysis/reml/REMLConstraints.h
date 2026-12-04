#pragma once

#include <Eigen/Dense>

#include <vector>

namespace reml_constraints {
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

// Strictly negative components are replaced by phenotypic_variance * 1e-6.
// The floor minus each old value is summed in double precision and divided
// among the components that were not constrained; only unconstrained
// components strictly greater than that delta are reduced.
template <typename Scalar>
int constrain_univariate(Vector<Scalar>& varcmp, double phenotypic_variance);

// Legacy bivariate constraint. Delta is shared by both traits and is never
// reset, so trait 2 starts from trait 1's divided delta and divides again
// with its own unconstrained count. Both traits use trait1_variance for the
// floor. Markers use each trait's local loop index while redistribution
// tests the marker at the global component position, and the result is the
// number of distinct marked indices rather than the number of negatives.
template <typename Scalar>
int constrain_bivariate(Vector<Scalar>& varcmp,
                        const std::vector<int>& trait1_positions,
                        const std::vector<int>& trait2_positions,
                        double trait1_variance);

extern template int constrain_univariate<float>(Vector<float>&, double);
extern template int constrain_univariate<double>(Vector<double>&, double);

extern template int constrain_bivariate<float>(Vector<float>&,
                                               const std::vector<int>&, const std::vector<int>&, double);
extern template int constrain_bivariate<double>(Vector<double>&,
                                                const std::vector<int>&, const std::vector<int>&, double);
} // namespace reml_constraints
