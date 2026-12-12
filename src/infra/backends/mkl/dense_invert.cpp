#include "infra/matrix_inverse.h"

#include <Eigen/Dense>

namespace matrix_operations {

// On MKL pairs, Eigen::PartialPivLU already calls LAPACKE_dgetrf through
// EIGEN_USE_MKL_ALL; keeping the Eigen path preserves the pinned reference
// numerics byte for byte.
bool inverse_lu(Eigen::MatrixXd& matrix, double& logdet) {
    Eigen::PartialPivLU<Eigen::MatrixXd> lu(matrix);
    const double det = lu.determinant();
    if (det >= 1e-10 || det <= -1e-10) {
        logdet = lu.matrixLU().diagonal().array().abs().log().sum();
        matrix = lu.inverse();
        return true;
    }
    return false;
}

} // namespace matrix_operations
