#include "infra/matrix_inverse.h"
#include "infra/symmetric_eigen.h"

#include "BackendHooks.h"

namespace gcta_linalg {
namespace cpu {

bool cholesky_inverse(const ExecutionContext&, Eigen::MatrixXd& matrix, double& logdet) {
    if (matrix.rows() == 0) {
        logdet = 0.0;
        return true;
    }
    return inverse_by_cholesky(matrix, logdet);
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
