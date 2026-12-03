#pragma once

#include "infra/Logger.h"
#include "infra/fortran_blas.h"

#include <Eigen/Dense>

#include <limits>

static_assert(std::numeric_limits<double>::is_iec559, "Not a supported compiler");

// two step to inverse the matrix

enum class INVmethod : unsigned {
    INV_LLT = 1,
    INV_LU = 2,
    INV_QR = 3,
    INV_FQR = 4,
    INV_SVD = 5,
    INV_ERR = 100
};

template <typename MatrixType>
bool inverseByCholesky(MatrixType& matrix, double& logdet) {
    auto* vi = matrix.data();
    Eigen::Matrix<typename MatrixType::Scalar, Eigen::Dynamic, 1> diag = matrix.diagonal();

    int info, cols = (int)matrix.cols();
    char uplo = 'L';
    LOGGER.ts("LLT");
#if GCTA_CPU_x86
    dpotrf(&uplo, &cols, vi, &cols, &info);
#else
    dpotrf_(&uplo, &cols, vi, &cols, &info);
#endif
    if (info == 0) {
        logdet = matrix.diagonal().array().square().log().sum();
#if GCTA_CPU_x86
        dpotri(&uplo, &cols, vi, &cols, &info);
#else
        dpotri_(&uplo, &cols, vi, &cols, &info);
#endif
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
bool SquareMatrixInverse(MatrixType& matrix, double& logdet, int& rank, INVmethod& method) {
    int dimension = matrix.rows();
    bool ret = false;
    switch (method) {
    case INVmethod::INV_LLT: {
        if (inverseByCholesky(matrix, logdet)) {
            method = INVmethod::INV_LLT;
            ret = true;
            break;
        }
    }
    case INVmethod::INV_LU: {
        Eigen::PartialPivLU<MatrixType> lu(matrix);
        double det = lu.determinant();
        if (det >= 1e-10 || det <= -1e-10) {
            logdet = lu.matrixLU().diagonal().array().abs().log().sum();
            matrix = lu.inverse();
            method = INVmethod::INV_LU;
            ret = true;
            break;
        }
    }
    case INVmethod::INV_QR: {
        Eigen::HouseholderQR<MatrixType> qr(matrix);
        double det = qr.absDeterminant();
        if (det > 1e-16) {
            logdet = qr.logAbsDeterminant();
            matrix = qr.solve(MatrixType::Identity(dimension, dimension));
            method = INVmethod::INV_QR;
            ret = true;
            break;
        }
    }
    case INVmethod::INV_FQR:
        // not necessary
        {
            Eigen::ColPivHouseholderQR<MatrixType> qr(matrix);
            if (qr.isInvertible()) {
                logdet = qr.logAbsDeterminant();
                matrix = qr.inverse();
                method = INVmethod::INV_QR;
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
    case INVmethod::INV_SVD:;
    default:
        rank = 0;
        ret = false;
        method = INVmethod::INV_ERR;
    }
    return ret;
}

template <typename T>
int sgn(T val) {
    return (T(0) < val) - (val < T(0));
}

namespace MatrixOperations {

bool inverse_llt(Eigen::MatrixXd& matrix, double& logdet);

} // namespace MatrixOperations
