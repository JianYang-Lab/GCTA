#include "analysis/reml/REMLInversion.h"

#include "analysis/reml/REMLBending.h"

#include "infra/Logger.h"
#include "infra/matrix_inverse.h"

#include "linalg/DenseSolvers.h"

#include <Eigen/Dense>

#include <cmath>
#include <ostream>
#include <type_traits>
#include <vector>

namespace {

// SquareMatrixInverse uses double-precision LAPACK entry points. Promote the
// float instantiation so the same inversion engine serves both precisions.
// When the caller selects CUDA and requests Cholesky inversion (the default),
// run Cholesky through gcta_linalg::cholesky_inverse (cuSOLVER) first; if the
// matrix is not positive definite, fall back to the standard LU/QR sequence
// identically to the CPU path. Non-Cholesky explicit methods on CUDA fail
// loudly instead of silently running on CPU.
template <typename Scalar>
bool invert_square(reml_inversion::Matrix<Scalar>& matrix, double& logdet, int& rank, INVmethod& method,
                   const gcta_linalg::ExecutionContext& execution_context) {
    if (execution_context.backend == gcta_linalg::BackendKind::Cuda) {
        if (method != INVmethod::InvLlt) {
            throw std::runtime_error(
                "reml_inversion: --device cuda supports Cholesky (--inversion 0 or 1) only");
        }
        if constexpr (std::is_same<Scalar, double>::value) {
            if (gcta_linalg::cholesky_inverse(execution_context, matrix, logdet)) {
                method = INVmethod::InvLlt;
                return true;
            }
        } else {
            reml_inversion::Matrix<double> promoted = matrix.template cast<double>();
            if (gcta_linalg::cholesky_inverse(execution_context, promoted, logdet)) {
                matrix = promoted.template cast<Scalar>();
                method = INVmethod::InvLlt;
                return true;
            }
        }
        // Matrix was not SPD under cuSOLVER Cholesky; continue through LU/QR
        // fallback matching square_matrix_inverse's fallthrough from InvLlt.
        INVmethod fallback = INVmethod::InvLu;
        if constexpr (std::is_same<Scalar, double>::value) {
            const bool ok = square_matrix_inverse(matrix, logdet, rank, fallback);
            method = fallback;
            return ok;
        } else {
            reml_inversion::Matrix<double> promoted = matrix.template cast<double>();
            const bool ok = square_matrix_inverse(promoted, logdet, rank, fallback);
            matrix = promoted.template cast<Scalar>();
            method = fallback;
            return ok;
        }
    }

    if constexpr (std::is_same<Scalar, double>::value) {
        return square_matrix_inverse(matrix, logdet, rank, method);
    } else {
        reml_inversion::Matrix<double> promoted = matrix.template cast<double>();
        const bool success = square_matrix_inverse(promoted, logdet, rank, method);
        matrix = promoted.template cast<Scalar>();
        return success;
    }
}

} // namespace

template <typename Scalar>
bool reml_inversion::invert_v(const std::vector<Matrix<Scalar>>& components,
                              const std::vector<int>& component_indices, int sample_count,
                              const Vector<Scalar>& variance, const Policy& policy,
                              Matrix<Scalar>& inverse, double& logdet) {
    inverse = Matrix<Scalar>::Zero(sample_count, sample_count);
    if (component_indices.size() == 1) {
        inverse.diagonal() = Vector<Scalar>::Constant(sample_count, 1.0 / variance[0]);
        logdet = sample_count * std::log(variance[0]);
        return true;
    }

    for (std::size_t i = 0; i < component_indices.size(); i++) {
        inverse += components[component_indices[i]] * variance[i];
    }

    INVmethod method = (policy.method_ == 0) ? INVmethod::InvLlt : static_cast<INVmethod>(policy.method_);
    int rank = 0;
    if (!invert_square(inverse, logdet, rank, method, policy.execution_context_)) {
        LOGGER << "Warning: the variance-covaraince matrix V is invertible." << std::endl;
        if (policy.diagonal_adjustment_ == 1) {
            LOGGER << "A small positive value is added to the diagonals. The results might not be reliable!" << std::endl;
            double diagonal_adjustment = inverse.diagonal().mean() * policy.diagonal_multiplier_;
            for (int j = 0; j < sample_count; j++) inverse(j, j) += diagonal_adjustment;
            // Reuse the method left by the failed attempt, as the legacy retry does.
            if (!invert_square(inverse, logdet, rank, method, policy.execution_context_)) {
                LOGGER << "Still can't be inverted. Try --diag-adj 2 " << std::endl;
                return false;
            }
        } else if (policy.diagonal_adjustment_ == 2) {
            LOGGER << "Switching to the \"bending\" approach to invert V. This method hasn't been tested extensively. The results might not be reliable!" << std::endl;
            Eigen::SelfAdjointEigenSolver<Matrix<Scalar>> eigensolver(inverse);
            Vector<Scalar> eval = eigensolver.eigenvalues();
            reml_bending::bend_eigenvalues(eval, policy.diagonal_multiplier_);
            eval.array() = 1.0 / eval.array();
            inverse = eigensolver.eigenvectors() * Eigen::DiagonalMatrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>(eval) * eigensolver.eigenvectors().transpose();
        } else if (policy.diagonal_adjustment_ == 0) {
            return false;
        } else {
            LOGGER.e(0, "the variance-covariance matrix V is not invertible.\nWe may try --diag-adj 1 to add a small constant value to the diagonals or --diag-adj 2 to bend the matrix V.");
        }
    }
    return true;
}

template <typename Scalar>
double reml_inversion::invert_p(const Matrix<Scalar>& inverse_v, const Matrix<Scalar>& covariates,
                                const Policy& policy, Matrix<Scalar>& inverse_vx,
                                Matrix<Scalar>& inverse_xt_vx, Matrix<Scalar>& projection) {
    inverse_vx = inverse_v * covariates;
    inverse_xt_vx = covariates.transpose() * inverse_vx;
    double logdet = 0.0;
    int rank = 0;
    INVmethod method = (policy.method_ == 0) ? INVmethod::InvLlt : static_cast<INVmethod>(policy.method_);
    // X' V^-1 X is tiny (num_covar x num_covar); keep it on CPU so it never
    // pays GPU transfer latency or fails on non-LLT fallback options.
    if (!invert_square(inverse_xt_vx, logdet, rank, method, gcta_linalg::ExecutionContext{})) {
        LOGGER.e(0, "\n  the X^t * V^-1 * X matrix is not invertible. Please check the covariate(s) and/or the environmental factor(s).");
    }
    projection = inverse_v - inverse_vx * inverse_xt_vx * inverse_vx.transpose();
    return logdet;
}

template bool reml_inversion::invert_v<float>(const std::vector<Matrix<float>>&,
                                              const std::vector<int>&, int, const Vector<float>&, const Policy&,
                                              Matrix<float>&, double&);
template bool reml_inversion::invert_v<double>(const std::vector<Matrix<double>>&,
                                               const std::vector<int>&, int, const Vector<double>&, const Policy&,
                                               Matrix<double>&, double&);

template double reml_inversion::invert_p<float>(const Matrix<float>&, const Matrix<float>&,
                                                const Policy&, Matrix<float>&, Matrix<float>&, Matrix<float>&);
template double reml_inversion::invert_p<double>(const Matrix<double>&, const Matrix<double>&,
                                                 const Policy&, Matrix<double>&, Matrix<double>&, Matrix<double>&);
