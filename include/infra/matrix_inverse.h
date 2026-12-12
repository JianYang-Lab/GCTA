#pragma once

#include "infra/Logger.h"
#include "infra/numeric_backend.h"

#include <Eigen/Dense>

#include <limits>
#include <type_traits>

static_assert(std::numeric_limits<double>::is_iec559, "Not a supported compiler");

namespace matrix_operations {

bool inverse_llt(Eigen::MatrixXd& matrix, double& logdet);
bool inverse_lu(Eigen::MatrixXd& matrix, double& logdet);

} // namespace matrix_operations

// two step to inverse the matrix

enum class INVmethod : unsigned {
    InvLlt = 1,
    InvLu = 2,
    InvQr = 3,
    InvFqr = 4,
    InvSvd = 5,
    InvErr = 100
};

template <typename MatrixType>
bool inverse_by_cholesky(MatrixType& matrix, double& logdet) {
    auto* vi = matrix.data();
    Eigen::Matrix<typename MatrixType::Scalar, Eigen::Dynamic, 1> diag = matrix.diagonal();

    int info, cols = (int)matrix.cols();
    char uplo = 'L';
    LOGGER.ts("LLT");
    numeric_backend::potrf(&uplo, &cols, vi, &cols, &info);
    if (info == 0) {
        logdet = matrix.diagonal().array().square().log().sum();
        numeric_backend::potri(&uplo, &cols, vi, &cols, &info);
        if (info == 0) {
            matrix.template triangularView<Eigen::Upper>() = matrix.transpose();
            return true;
        }
    }

    matrix.template triangularView<Eigen::Lower>() = matrix.transpose();
    matrix.diagonal() = diag;
    return false;
}

template <typename MatrixType>
bool square_matrix_inverse(MatrixType& matrix, double& logdet, int& rank, INVmethod& method) {
    int dimension = matrix.rows();
    bool ret = false;
    switch (method) {
    case INVmethod::InvLlt: {
        if (inverse_by_cholesky(matrix, logdet)) {
            method = INVmethod::InvLlt;
            ret = true;
            break;
        }
    }
    case INVmethod::InvLu: {
        if constexpr (std::is_same<MatrixType, Eigen::MatrixXd>::value) {
            if (matrix_operations::inverse_lu(matrix, logdet)) {
                method = INVmethod::InvLu;
                ret = true;
                break;
            }
        } else {
            Eigen::PartialPivLU<MatrixType> lu(matrix);
            double det = lu.determinant();
            if (det >= 1e-10 || det <= -1e-10) {
                logdet = lu.matrixLU().diagonal().array().abs().log().sum();
                matrix = lu.inverse();
                method = INVmethod::InvLu;
                ret = true;
                break;
            }
        }
    }
    case INVmethod::InvQr: {
        Eigen::HouseholderQR<MatrixType> qr(matrix);
        double det = qr.absDeterminant();
        if (det > 1e-16) {
            logdet = qr.logAbsDeterminant();
            matrix = qr.solve(MatrixType::Identity(dimension, dimension));
            method = INVmethod::InvQr;
            ret = true;
            break;
        }
    }
    case INVmethod::InvFqr:
        // not necessary
        {
            Eigen::ColPivHouseholderQR<MatrixType> qr(matrix);
            if (qr.isInvertible()) {
                logdet = qr.logAbsDeterminant();
                matrix = qr.inverse();
                method = INVmethod::InvQr;
                ret = true;
                break;
            } else {
                rank = qr.rank();
                // it will be extreme slow or not accurate
                if (dimension > 50000 || 1.0 * rank / dimension < 0.99) {
                    ret = false;
                    break;
                }
            }
        }
    case INVmethod::InvSvd:;
    default:
        rank = 0;
        ret = false;
        method = INVmethod::InvErr;
    }
    return ret;
}

template <typename T>
int sgn(T val) {
    return (T(0) < val) - (val < T(0));
}
