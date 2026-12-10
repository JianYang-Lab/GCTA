#pragma once

// Backend-neutral Cholesky inverse + log-determinant for symmetric positive
// definite matrices (in-place lower/full overwrite) and dense symmetric
// eigendecomposition. CPU keeps the existing LAPACK / Eigen reference numerics
// byte-identical; CUDA runs through cuSOLVER (cusolverDn*potrf/*potri and
// cusolverDn*syevd) and fails loudly when GCTA_ENABLE_CUDA is OFF.
#include "linalg/ExecutionContext.hpp"
#include "linalg/MatrixView.hpp"

#include <Eigen/Dense>

namespace gcta_linalg {

/// Result of a dense symmetric eigendecomposition: eigenvalues in ascending
/// order and orthonormal eigenvectors whose column j corresponds to
/// eigenvalues_[j].
struct SymmetricEigenResult {
    Eigen::VectorXd eigenvalues_;
    Eigen::MatrixXd eigenvectors_;
};

/// Factorize and invert an $n \times n$ symmetric positive-definite matrix in
/// place via Cholesky ($A = L L^T$), writing the symmetric inverse back into
/// @p matrix and setting @p logdet = $\log\det(A) = 2\sum_i \log L_{ii}$.
///
/// Returns true on success. Returns false (leaving @p matrix restored to its
/// original lower/upper symmetric entries when feasible) if the matrix is not
/// positive definite (Cholesky info > 0). Throws std::invalid_argument /
/// std::overflow_error / std::runtime_error on invalid arguments, index
/// overflow, or unavailable CUDA backend/device.
bool cholesky_inverse(const ExecutionContext& context, Eigen::MatrixXd& matrix, double& logdet);

/// Full eigendecomposition of a dense symmetric matrix (reading its lower
/// triangle). CPU delegates to infra::symmetric_eigen (MKL/Eigen on Linux and
/// Windows, Accelerate dsyevd on macOS); CUDA delegates to cuSOLVER
/// cusolverDnDsyevd (or fails loudly when GCTA_ENABLE_CUDA is OFF).
SymmetricEigenResult symmetric_eigen(const ExecutionContext& context, const Eigen::MatrixXd& matrix);

} // namespace gcta_linalg
