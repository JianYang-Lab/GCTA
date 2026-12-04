#pragma once

#include <Eigen/Dense>

#include <vector>

namespace reml_summary {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

// Variance components are grouped by trait. Univariate analyses put every
// component in trait1 and leave trait2 empty.
struct VarianceLayout {
    std::vector<int> trait1_;
    std::vector<int> trait2_;
};

struct Estimate {
    double estimate_ = 0.0;
    double sampling_variance_ = 0.0;
};

struct VpEstimates {
    Estimate trait1_;
    Estimate trait2_;
};

template <typename Scalar>
VpEstimates calculate_vp(const Vector<Scalar>& varcmp,
                         const Matrix<Scalar>& information,
                         const VarianceLayout& layout);

template <typename Scalar>
Estimate calculate_hsq(const Vector<Scalar>& varcmp,
                       const Matrix<Scalar>& information,
                       const VarianceLayout& layout,
                       const VpEstimates& phenotypic_variance_estimates, int component);

template <typename Scalar>
Estimate calculate_sum_hsq(const Vector<Scalar>& varcmp,
                           const Matrix<Scalar>& information,
                           const VarianceLayout&,
                           const VpEstimates& phenotypic_variance_estimates);

extern template VpEstimates calculate_vp<float>(const Vector<float>&,
                                                const Matrix<float>&, const VarianceLayout&);
extern template VpEstimates calculate_vp<double>(const Vector<double>&,
                                                 const Matrix<double>&, const VarianceLayout&);

extern template Estimate calculate_hsq<float>(const Vector<float>&,
                                              const Matrix<float>&, const VarianceLayout&, const VpEstimates&, int);
extern template Estimate calculate_hsq<double>(const Vector<double>&,
                                               const Matrix<double>&, const VarianceLayout&, const VpEstimates&, int);

extern template Estimate calculate_sum_hsq<float>(const Vector<float>&,
                                                  const Matrix<float>&, const VarianceLayout&, const VpEstimates&);
extern template Estimate calculate_sum_hsq<double>(const Vector<double>&,
                                                   const Matrix<double>&, const VarianceLayout&, const VpEstimates&);
} // namespace reml_summary
