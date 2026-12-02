#pragma once

#include <Eigen/Dense>

#include <vector>

namespace REMLSummary {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

// Variance components are grouped by trait. Univariate analyses put every
// component in trait1 and leave trait2 empty.
struct VarianceLayout {
    std::vector<int> trait1;
    std::vector<int> trait2;
};

struct Estimate {
    double estimate = 0.0;
    double samplingVariance = 0.0;
};

struct VpEstimates {
    Estimate trait1;
    Estimate trait2;
};

template <typename Scalar>
VpEstimates calculateVp(const Vector<Scalar>& varcmp,
                        const Matrix<Scalar>& information,
                        const VarianceLayout& layout);

template <typename Scalar>
Estimate calculateHsq(const Vector<Scalar>& varcmp,
                      const Matrix<Scalar>& information,
                      const VarianceLayout& layout,
                      const VpEstimates& phenotypicVarianceEstimates, int component);

template <typename Scalar>
Estimate calculateSumHsq(const Vector<Scalar>& varcmp,
                         const Matrix<Scalar>& information,
                         const VarianceLayout&,
                         const VpEstimates& phenotypicVarianceEstimates);

extern template VpEstimates calculateVp<float>(const Vector<float>&,
                                               const Matrix<float>&, const VarianceLayout&);
extern template VpEstimates calculateVp<double>(const Vector<double>&,
                                                const Matrix<double>&, const VarianceLayout&);

extern template Estimate calculateHsq<float>(const Vector<float>&,
                                             const Matrix<float>&, const VarianceLayout&, const VpEstimates&, int);
extern template Estimate calculateHsq<double>(const Vector<double>&,
                                              const Matrix<double>&, const VarianceLayout&, const VpEstimates&, int);

extern template Estimate calculateSumHsq<float>(const Vector<float>&,
                                                const Matrix<float>&, const VarianceLayout&, const VpEstimates&);
extern template Estimate calculateSumHsq<double>(const Vector<double>&,
                                                 const Matrix<double>&, const VarianceLayout&, const VpEstimates&);
} // namespace REMLSummary
