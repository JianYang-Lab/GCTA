#ifndef REML_CONSTRAINTS_H
#define REML_CONSTRAINTS_H

#include <Eigen/Dense>

#include <vector>

namespace REMLConstraints {
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

// Strictly negative components are replaced by phenotypicVariance * 1e-6.
// The floor minus each old value is summed in double precision and divided
// among the components that were not constrained; only unconstrained
// components strictly greater than that delta are reduced.
template <typename Scalar>
int constrainUnivariate(Vector<Scalar>& varcmp, double phenotypicVariance);

// Legacy bivariate constraint. Delta is shared by both traits and is never
// reset, so trait 2 starts from trait 1's divided delta and divides again
// with its own unconstrained count. Both traits use trait1Variance for the
// floor. Markers use each trait's local loop index while redistribution
// tests the marker at the global component position, and the result is the
// number of distinct marked indices rather than the number of negatives.
template <typename Scalar>
int constrainBivariate(Vector<Scalar>& varcmp,
                       const std::vector<int>& trait1Positions,
                       const std::vector<int>& trait2Positions,
                       double trait1Variance);

extern template int constrainUnivariate<float>(Vector<float>&, double);
extern template int constrainUnivariate<double>(Vector<double>&, double);

extern template int constrainBivariate<float>(Vector<float>&,
                                              const std::vector<int>&, const std::vector<int>&, double);
extern template int constrainBivariate<double>(Vector<double>&,
                                               const std::vector<int>&, const std::vector<int>&, double);
} // namespace REMLConstraints

#endif
