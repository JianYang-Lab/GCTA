#pragma once

#include "linalg/ExecutionContext.hpp"

#include <Eigen/Dense>

#include <vector>

namespace reml_inversion {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

struct Policy {
    int method_ = 0;
    int diagonal_adjustment_ = 0;
    double diagonal_multiplier_ = 0.01;
    gcta_linalg::ExecutionContext execution_context_;
};

// Logs the one step of a CUDA run that leaves the device: the backend inverts
// V with Cholesky only, so a V that is not positive definite (or a method that
// selects LU) is inverted on the CPU. The CPU backend has nothing to report.
void note_lu_fallback(const gcta_linalg::ExecutionContext& execution_context);

template <typename Scalar>
bool invert_v(const std::vector<Matrix<Scalar>>& components,
              const std::vector<int>& component_indices, int sample_count,
              const Vector<Scalar>& variance, const Policy& policy,
              Matrix<Scalar>& inverse, double& logdet);

template <typename Scalar>
double invert_p(const Matrix<Scalar>& inverse_v, const Matrix<Scalar>& covariates,
                const Policy& policy, Matrix<Scalar>& inverse_vx,
                Matrix<Scalar>& inverse_xt_vx, Matrix<Scalar>& projection);

extern template bool invert_v<float>(const std::vector<Matrix<float>>&,
                                     const std::vector<int>&, int, const Vector<float>&, const Policy&,
                                     Matrix<float>&, double&);
extern template bool invert_v<double>(const std::vector<Matrix<double>>&,
                                      const std::vector<int>&, int, const Vector<double>&, const Policy&,
                                      Matrix<double>&, double&);

extern template double invert_p<float>(const Matrix<float>&, const Matrix<float>&,
                                       const Policy&, Matrix<float>&, Matrix<float>&, Matrix<float>&);
extern template double invert_p<double>(const Matrix<double>&, const Matrix<double>&,
                                        const Policy&, Matrix<double>&, Matrix<double>&, Matrix<double>&);
} // namespace reml_inversion
