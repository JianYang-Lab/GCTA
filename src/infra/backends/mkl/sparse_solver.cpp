#include "infra/sparse_solver.h"

#include <Eigen/SparseCholesky>

namespace infra {
namespace {

template <typename Scalar, typename VectorType>
bool solve_oneshot_eigen(const Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>& matrix, const VectorType& rhs,
                         VectorType& solution) {
    if (matrix.rows() != matrix.cols() || matrix.rows() != rhs.size()) return false;
    if (matrix.rows() == 0) {
        solution.resize(0);
        return true;
    }
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>> solver;
    solver.compute(matrix);
    if (solver.info() != Eigen::Success) return false;
    solution = solver.solve(rhs);
    return solver.info() == Eigen::Success;
}

} // namespace

struct SparseSpdSolver::Impl {
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double, Eigen::ColMajor, int>> solver_;
    Eigen::Index dim_ = 0;
    bool ready_ = false;
};

SparseSpdSolver::SparseSpdSolver() : impl_(std::make_unique<Impl>()) {
}

SparseSpdSolver::~SparseSpdSolver() = default;

SparseSpdSolver::SparseSpdSolver(SparseSpdSolver&&) noexcept = default;

SparseSpdSolver& SparseSpdSolver::operator=(SparseSpdSolver&&) noexcept = default;

bool SparseSpdSolver::compute(const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& matrix) {
    impl_->ready_ = false;
    impl_->dim_ = 0;
    if (matrix.rows() != matrix.cols()) return false;
    if (matrix.rows() == 0) {
        impl_->ready_ = true;
        return true;
    }
    impl_->solver_.compute(matrix);
    if (impl_->solver_.info() != Eigen::Success) return false;
    impl_->dim_ = matrix.rows();
    impl_->ready_ = true;
    return true;
}

bool SparseSpdSolver::solve(const Eigen::MatrixXd& rhs, Eigen::MatrixXd& solution) const {
    if (!impl_->ready_ || rhs.rows() != impl_->dim_) return false;
    if (impl_->dim_ == 0 || rhs.cols() == 0) {
        solution.resize(impl_->dim_, rhs.cols());
        return true;
    }
    solution = impl_->solver_.solve(rhs);
    return impl_->solver_.info() == Eigen::Success;
}

bool SparseSpdSolver::solve(const Eigen::VectorXd& rhs, Eigen::VectorXd& solution) const {
    if (!impl_->ready_ || rhs.size() != impl_->dim_) return false;
    if (impl_->dim_ == 0) {
        solution.resize(0);
        return true;
    }
    solution = impl_->solver_.solve(rhs);
    return impl_->solver_.info() == Eigen::Success;
}

bool sparse_spd_solve(const Eigen::SparseMatrix<double, Eigen::ColMajor, long long>& matrix,
                      const Eigen::VectorXd& rhs, Eigen::VectorXd& solution) {
    return solve_oneshot_eigen<double, Eigen::VectorXd>(matrix, rhs, solution);
}

bool sparse_spd_solve(const Eigen::SparseMatrix<float, Eigen::ColMajor, long long>& matrix,
                      const Eigen::VectorXf& rhs, Eigen::VectorXf& solution) {
    return solve_oneshot_eigen<float, Eigen::VectorXf>(matrix, rhs, solution);
}

} // namespace infra
