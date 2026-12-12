#include "infra/sparse_solver.h"

#include "sparse_solver_raw.h"

#include <cstddef>
#include <limits>
#include <vector>

namespace infra {
namespace {

template <typename Scalar, typename StorageIndex>
bool extract_lower_csc(const Eigen::SparseMatrix<Scalar, Eigen::ColMajor, StorageIndex>& matrix,
                       std::vector<long>& col_starts, std::vector<int>& row_indices, std::vector<Scalar>& values) {
    if (matrix.rows() != matrix.cols()) return false;
    if (matrix.rows() > static_cast<Eigen::Index>(std::numeric_limits<int>::max())) return false;
    const int dim = static_cast<int>(matrix.rows());
    col_starts.resize(static_cast<std::size_t>(dim) + 1);
    row_indices.clear();
    values.clear();
    row_indices.reserve(static_cast<std::size_t>(matrix.nonZeros()));
    values.reserve(static_cast<std::size_t>(matrix.nonZeros()));
    for (int col = 0; col < dim; col++) {
        col_starts[static_cast<std::size_t>(col)] = static_cast<long>(row_indices.size());
        for (typename Eigen::SparseMatrix<Scalar, Eigen::ColMajor, StorageIndex>::InnerIterator it(matrix, col); it;
             ++it) {
            const int row = static_cast<int>(it.row());
            if (row >= col) {
                row_indices.push_back(row);
                values.push_back(it.value());
            }
        }
    }
    col_starts[static_cast<std::size_t>(dim)] = static_cast<long>(row_indices.size());
    return true;
}

} // namespace

struct SparseSpdSolver::Impl {
    int dim_ = 0;
    bool ready_ = false;
    accelerate_sparse::FactorHandle* handle_ = nullptr;

    void release() {
        accelerate_sparse::destroy_double(handle_);
        handle_ = nullptr;
        ready_ = false;
        dim_ = 0;
    }

    ~Impl() {
        release();
    }
};

SparseSpdSolver::SparseSpdSolver() : impl_(std::make_unique<Impl>()) {
}

SparseSpdSolver::~SparseSpdSolver() = default;

SparseSpdSolver::SparseSpdSolver(SparseSpdSolver&&) noexcept = default;

SparseSpdSolver& SparseSpdSolver::operator=(SparseSpdSolver&&) noexcept = default;

bool SparseSpdSolver::compute(const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& matrix) {
    impl_->release();
    if (matrix.rows() != matrix.cols()) return false;
    if (matrix.rows() == 0) {
        impl_->ready_ = true;
        return true;
    }
    std::vector<long> col_starts;
    std::vector<int> row_indices;
    std::vector<double> values;
    if (!extract_lower_csc(matrix, col_starts, row_indices, values)) return false;

    const int dim = static_cast<int>(matrix.rows());
    accelerate_sparse::FactorHandle* handle =
        accelerate_sparse::factor_double(dim, col_starts.data(), row_indices.data(), values.data());
    if (handle == nullptr) return false;
    impl_->dim_ = dim;
    impl_->handle_ = handle;
    impl_->ready_ = true;
    return true;
}

bool SparseSpdSolver::solve(const Eigen::MatrixXd& rhs, Eigen::MatrixXd& solution) const {
    if (!impl_->ready_ || rhs.rows() != impl_->dim_) return false;
    if (impl_->dim_ == 0 || rhs.cols() == 0) {
        solution.resize(impl_->dim_, rhs.cols());
        return true;
    }
    solution.resize(impl_->dim_, rhs.cols());
    accelerate_sparse::solve_double_matrix(impl_->handle_, impl_->dim_, static_cast<int>(rhs.cols()), rhs.data(),
                                           static_cast<int>(rhs.outerStride()), solution.data(),
                                           static_cast<int>(solution.outerStride()));
    return true;
}

bool SparseSpdSolver::solve(const Eigen::VectorXd& rhs, Eigen::VectorXd& solution) const {
    if (!impl_->ready_ || rhs.size() != impl_->dim_) return false;
    if (impl_->dim_ == 0) {
        solution.resize(0);
        return true;
    }
    solution.resize(impl_->dim_);
    accelerate_sparse::solve_double_vector(impl_->handle_, impl_->dim_, rhs.data(), solution.data());
    return true;
}

bool sparse_spd_solve(const Eigen::SparseMatrix<double, Eigen::ColMajor, long long>& matrix,
                      const Eigen::VectorXd& rhs, Eigen::VectorXd& solution) {
    if (matrix.rows() != matrix.cols() || matrix.rows() != rhs.size()) return false;
    if (matrix.rows() == 0) {
        solution.resize(0);
        return true;
    }
    std::vector<long> col_starts;
    std::vector<int> row_indices;
    std::vector<double> values;
    if (!extract_lower_csc(matrix, col_starts, row_indices, values)) return false;
    solution.resize(matrix.rows());
    return accelerate_sparse::solve_oneshot_double(static_cast<int>(matrix.rows()), col_starts.data(),
                                                   row_indices.data(), values.data(), rhs.data(), solution.data());
}

bool sparse_spd_solve(const Eigen::SparseMatrix<float, Eigen::ColMajor, long long>& matrix,
                      const Eigen::VectorXf& rhs, Eigen::VectorXf& solution) {
    if (matrix.rows() != matrix.cols() || matrix.rows() != rhs.size()) return false;
    if (matrix.rows() == 0) {
        solution.resize(0);
        return true;
    }
    std::vector<long> col_starts;
    std::vector<int> row_indices;
    std::vector<float> values;
    if (!extract_lower_csc(matrix, col_starts, row_indices, values)) return false;
    solution.resize(matrix.rows());
    return accelerate_sparse::solve_oneshot_float(static_cast<int>(matrix.rows()), col_starts.data(),
                                                  row_indices.data(), values.data(), rhs.data(), solution.data());
}

} // namespace infra
