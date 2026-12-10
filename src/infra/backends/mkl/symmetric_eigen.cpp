#include "infra/symmetric_eigen.h"

#include <Eigen/Eigenvalues>

namespace infra {

// Eigen's SelfAdjointEigenSolver calls LAPACKE_dsyev in this build: the MKL
// pair defines EIGEN_USE_MKL_ALL, and PCA used the solver directly before the
// backend wrapper existed, so the numerics of the pinned reference stay.
SymmetricEigen symmetric_eigen(const Eigen::MatrixXd& matrix) {
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(matrix);
    SymmetricEigen result;
    result.eigenvalues_ = solver.eigenvalues();
    result.eigenvectors_ = solver.eigenvectors();
    return result;
}

} // namespace infra
