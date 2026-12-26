#include "infra/numeric_backend.h"
#include "infra/symmetric_eigen.h"

#include "BackendHooks.h"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace gcta_linalg {
namespace cpu {
namespace {

numeric_backend::BlasIndex narrow_blas_index(Eigen::Index value, const char* name) {
    if (value > static_cast<Eigen::Index>(std::numeric_limits<numeric_backend::BlasIndex>::max())) {
        throw std::overflow_error(std::string("cholesky_inverse: ") + name + " exceeds the LP64 BLAS index range");
    }
    return static_cast<numeric_backend::BlasIndex>(value);
}

} // namespace

bool cholesky_inverse(const ExecutionContext&, Eigen::MatrixXd& matrix, double& logdet) {
    if (matrix.rows() == 0) {
        logdet = 0.0;
        return true;
    }
    numeric_backend::BlasIndex cols = narrow_blas_index(matrix.cols(), "matrix.cols");
    const Eigen::VectorXd diag = matrix.diagonal();
    numeric_backend::BlasIndex info = 0;
    char uplo = 'L';
    numeric_backend::potrf(&uplo, &cols, matrix.data(), &cols, &info);
    if (info == 0) {
        logdet = matrix.diagonal().array().square().log().sum();
        numeric_backend::potri(&uplo, &cols, matrix.data(), &cols, &info);
        if (info == 0) {
            matrix.triangularView<Eigen::Upper>() = matrix.transpose();
            return true;
        }
    }
    matrix.triangularView<Eigen::Lower>() = matrix.transpose();
    matrix.diagonal() = diag;
    return false;
}

SymmetricEigenResult symmetric_eigen(const ExecutionContext&, const Eigen::MatrixXd& matrix) {
    SymmetricEigenResult result;
    if (matrix.rows() == 0) return result;
    infra::SymmetricEigen decomposed = infra::symmetric_eigen(matrix);
    result.eigenvalues_ = std::move(decomposed.eigenvalues_);
    result.eigenvectors_ = std::move(decomposed.eigenvectors_);
    return result;
}

} // namespace cpu
} // namespace gcta_linalg
