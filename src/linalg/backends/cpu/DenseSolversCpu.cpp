#include "infra/matrix_inverse.h"
#include "infra/symmetric_eigen.h"

#include "BackendHooks.h"

#include <limits>
#include <stdexcept>

namespace gcta_linalg {
namespace cpu {

bool cholesky_inverse(const ExecutionContext&, Eigen::MatrixXd& matrix, double& logdet) {
    if (matrix.rows() > static_cast<Eigen::Index>(std::numeric_limits<int>::max())) {
        throw std::overflow_error("cholesky_inverse: matrix dimension exceeds 32-bit LAPACK range");
    }
    if (matrix.rows() == 0) {
        logdet = 0.0;
        return true;
    }
    return inverse_by_cholesky(matrix, logdet);
}

SymmetricEigenResult symmetric_eigen(const ExecutionContext&, const Eigen::MatrixXd& matrix) {
    if (matrix.rows() > static_cast<Eigen::Index>(std::numeric_limits<int>::max())) {
        throw std::overflow_error("symmetric_eigen: matrix dimension exceeds 32-bit LAPACK range");
    }
    SymmetricEigenResult result;
    if (matrix.rows() == 0) return result;
    infra::SymmetricEigen decomposed = infra::symmetric_eigen(matrix);
    result.eigenvalues_ = std::move(decomposed.eigenvalues_);
    result.eigenvectors_ = std::move(decomposed.eigenvectors_);
    return result;
}

} // namespace cpu
} // namespace gcta_linalg
