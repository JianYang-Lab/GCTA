#include "infra/matrix_inverse.h"

#include <Eigen/Dense>

namespace matrix_operations {

// On MKL pairs, Eigen::PartialPivLU already calls LAPACKE_dgetrf through
// EIGEN_USE_MKL_ALL; keeping the Eigen path preserves the pinned reference
// numerics byte for byte.
bool inverse_lu(Eigen::MatrixXd& matrix, double& logdet) {
    // Eigen's LAPACKE wrapper decrements raw 1-based ipiv entries unchecked and
    // applies them via permutation swaps; on a NaN pivot MKL dgetrf can produce
    // an invalid index that OOB-swaps before determinant() runs. Reject NaN up
    // front (as Accelerate's positive determinant check does) so finite LU
    // numerics stay byte-identical.
    if (matrix.array().isNaN().any()) return false;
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
