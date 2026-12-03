#include "analysis/reml/REMLInversion.h"

#include "analysis/reml/REMLBending.h"

#include "infra/Logger.h"
#include "infra/matrix_inverse.h"

#include <Eigen/Dense>

#include <cmath>
#include <ostream>
#include <type_traits>
#include <vector>

namespace {

// SquareMatrixInverse uses double-precision LAPACK entry points. Promote the
// float instantiation so the same inversion engine serves both precisions.
template <typename Scalar>
bool invertSquare(REMLInversion::Matrix<Scalar>& matrix, double& logdet, int& rank,
                  INVmethod& method) {
    if constexpr (std::is_same<Scalar, double>::value) {
        return SquareMatrixInverse(matrix, logdet, rank, method);
    } else {
        REMLInversion::Matrix<double> promoted = matrix.template cast<double>();
        const bool success = SquareMatrixInverse(promoted, logdet, rank, method);
        matrix = promoted.template cast<Scalar>();
        return success;
    }
}

} // namespace

template <typename Scalar>
bool REMLInversion::invertV(const std::vector<Matrix<Scalar>>& components,
                            const std::vector<int>& componentIndices, int sampleCount,
                            const Vector<Scalar>& variance, const Policy& policy,
                            Matrix<Scalar>& inverse, double& logdet) {
    inverse = Matrix<Scalar>::Zero(sampleCount, sampleCount);
    if (componentIndices.size() == 1) {
        inverse.diagonal() = Vector<Scalar>::Constant(sampleCount, 1.0 / variance[0]);
        logdet = sampleCount * std::log(variance[0]);
        return true;
    }

    for (int i = 0; i < static_cast<int>(componentIndices.size()); i++) {
        inverse += components[componentIndices[i]] * variance[i];
    }

    INVmethod method = (policy.method == 0) ? INVmethod::INV_LLT : static_cast<INVmethod>(policy.method);
    int rank = 0;
    if (!invertSquare(inverse, logdet, rank, method)) {
        LOGGER << "Warning: the variance-covaraince matrix V is invertible." << std::endl;
        if (policy.diagonalAdjustment == 1) {
            LOGGER << "A small positive value is added to the diagonals. The results might not be reliable!" << std::endl;
            double diagonal_adjustment = inverse.diagonal().mean() * policy.diagonalMultiplier;
            for (int j = 0; j < sampleCount; j++) inverse(j, j) += diagonal_adjustment;
            // Reuse the method left by the failed attempt, as the legacy retry does.
            if (!invertSquare(inverse, logdet, rank, method)) {
                LOGGER << "Still can't be inverted. Try --reml-alg-inv 2 " << std::endl;
                return false;
            }
        } else if (policy.diagonalAdjustment == 2) {
            LOGGER << "Switching to the \"bending\" approach to invert V. This method hasn't been tested extensively. The results might not be reliable!" << std::endl;
            Eigen::SelfAdjointEigenSolver<Matrix<Scalar>> eigensolver(inverse);
            Vector<Scalar> eval = eigensolver.eigenvalues();
            REMLBending::bendEigenvalues(eval, policy.diagonalMultiplier);
            eval.array() = 1.0 / eval.array();
            inverse = eigensolver.eigenvectors() * Eigen::DiagonalMatrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>(eval) * eigensolver.eigenvectors().transpose();
        } else if (policy.diagonalAdjustment == 0) {
            return false;
        } else {
            LOGGER.e(0, "the variance-covariance matrix V is not invertible.\nWe may try --reml-alg-inv 1 to add a small constant value to the diagonals or --reml-alg-inv 2 to bend the matrix V.");
        }
    }
    return true;
}

template <typename Scalar>
double REMLInversion::invertP(const Matrix<Scalar>& inverseV, const Matrix<Scalar>& covariates,
                              const Policy& policy, Matrix<Scalar>& inverseVX,
                              Matrix<Scalar>& inverseXtVX, Matrix<Scalar>& projection) {
    inverseVX = inverseV * covariates;
    inverseXtVX = covariates.transpose() * inverseVX;
    double logdet = 0.0;
    int rank = 0;
    INVmethod method = (policy.method == 0) ? INVmethod::INV_LLT : static_cast<INVmethod>(policy.method);
    if (!invertSquare(inverseXtVX, logdet, rank, method)) {
        LOGGER.e(0, "\n  the X^t * V^-1 * X matrix is not invertible. Please check the covariate(s) and/or the environmental factor(s).");
    }
    projection = inverseV - inverseVX * inverseXtVX * inverseVX.transpose();
    return logdet;
}

template bool REMLInversion::invertV<float>(const std::vector<Matrix<float>>&,
                                            const std::vector<int>&, int, const Vector<float>&, const Policy&,
                                            Matrix<float>&, double&);
template bool REMLInversion::invertV<double>(const std::vector<Matrix<double>>&,
                                             const std::vector<int>&, int, const Vector<double>&, const Policy&,
                                             Matrix<double>&, double&);

template double REMLInversion::invertP<float>(const Matrix<float>&, const Matrix<float>&,
                                              const Policy&, Matrix<float>&, Matrix<float>&, Matrix<float>&);
template double REMLInversion::invertP<double>(const Matrix<double>&, const Matrix<double>&,
                                               const Policy&, Matrix<double>&, Matrix<double>&, Matrix<double>&);
