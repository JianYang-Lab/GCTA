#include "infra/symmetric_eigen.h"

#include <Eigen/Eigenvalues>

namespace infra {

// Eigen's SelfAdjointEigenSolver calls LAPACKE_dsyev/ssyev in this build: the
// MKL pairs define EIGEN_USE_MKL_ALL, and the callers used the default solver
// directly before the backend wrapper existed, so keeping the same calls keeps
// the pinned reference numerics byte-identical.
SymmetricEigen symmetric_eigen(const Eigen::MatrixXd& matrix) {
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(matrix);
    SymmetricEigen result;
    result.eigenvalues_ = solver.eigenvalues();
    result.eigenvectors_ = solver.eigenvectors();
    return result;
}

Eigen::VectorXd symmetric_eigen_values(const Eigen::MatrixXd& matrix) {
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(matrix);
    return solver.eigenvalues();
}

SymmetricEigenFloat symmetric_eigen_float(const Eigen::MatrixXf& matrix) {
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solver(matrix);
    SymmetricEigenFloat result;
    result.eigenvalues_ = solver.eigenvalues();
    result.eigenvectors_ = solver.eigenvectors();
    return result;
}

Eigen::VectorXf symmetric_eigen_values_float(const Eigen::MatrixXf& matrix) {
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solver(matrix);
    return solver.eigenvalues();
}

} // namespace infra
