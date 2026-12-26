#include "infra/sparse_solver.h"

#include "sparse_solver_raw.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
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
    std::vector<std::pair<int, Scalar>> column_entries;
    for (int col = 0; col < dim; col++) {
        col_starts[static_cast<std::size_t>(col)] = static_cast<long>(row_indices.size());
        column_entries.clear();
        bool is_sorted = true;
        int previous_row = -1;
        for (typename Eigen::SparseMatrix<Scalar, Eigen::ColMajor, StorageIndex>::InnerIterator it(matrix, col); it;
             ++it) {
            const int row = static_cast<int>(it.row());
            if (row < col) continue;
            if (row <= previous_row) is_sorted = false;
            previous_row = row;
            column_entries.emplace_back(row, it.value());
        }
        // Eigen normally stores inner indices sorted, but a matrix assembled
        // from raw outer/inner arrays need not be; Accelerate and the pattern
        // lookup both require the canonical order.
        if (!is_sorted) {
            std::sort(column_entries.begin(), column_entries.end(),
                      [](const std::pair<int, Scalar>& left, const std::pair<int, Scalar>& right) {
                          return left.first < right.first;
                      });
        }
        for (const std::pair<int, Scalar>& entry : column_entries) {
            row_indices.push_back(entry.first);
            values.push_back(entry.second);
        }
    }
    col_starts[static_cast<std::size_t>(dim)] = static_cast<long>(row_indices.size());
    return true;
}

// Gather matrix values into the layout of a precomputed pattern. Structural
// entries the matrix omits (a zero variance component drops them) stay 0.0,
// and an entry outside the pattern makes the factorization impossible.
bool extract_values_for_pattern(const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& matrix,
                                const std::vector<long>& col_starts, const std::vector<int>& row_indices,
                                std::vector<double>& values) {
    if (col_starts.empty()) return false;
    const std::size_t pattern_dim = col_starts.size() - 1;
    if (pattern_dim > static_cast<std::size_t>(std::numeric_limits<int>::max())) return false;
    const int dim = static_cast<int>(pattern_dim);
    if (matrix.rows() != dim || matrix.cols() != dim) return false;
    values.assign(row_indices.size(), 0.0);
    for (int col = 0; col < dim; col++) {
        const long col_start = col_starts[static_cast<std::size_t>(col)];
        const long col_end = col_starts[static_cast<std::size_t>(col) + 1];
        if (col_start < 0 || col_end < col_start || col_end > static_cast<long>(row_indices.size())) return false;
        const int* column_rows = row_indices.data() + col_start;
        const int num_entries = static_cast<int>(col_end - col_start);
        for (Eigen::SparseMatrix<double, Eigen::ColMajor, int>::InnerIterator it(matrix, col); it; ++it) {
            const int row = static_cast<int>(it.row());
            if (row < col) continue;
            const int* position = std::lower_bound(column_rows, column_rows + num_entries, row);
            if (position == column_rows + num_entries || *position != row) return false;
            values[static_cast<std::size_t>(position - row_indices.data())] = it.value();
        }
    }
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
    if (rhs.cols() > static_cast<Eigen::Index>(std::numeric_limits<int>::max()) ||
        rhs.outerStride() > static_cast<Eigen::Index>(std::numeric_limits<int>::max())) {
        return false;
    }
    if (impl_->dim_ == 0 || rhs.cols() == 0) {
        solution.resize(impl_->dim_, rhs.cols());
        return true;
    }
    solution.resize(impl_->dim_, rhs.cols());
    if (solution.outerStride() > static_cast<Eigen::Index>(std::numeric_limits<int>::max())) return false;
    const int num_cols = static_cast<int>(rhs.cols());
    const int rhs_stride = static_cast<int>(rhs.outerStride());
    const int solution_stride = static_cast<int>(solution.outerStride());
    accelerate_sparse::solve_double_matrix(impl_->handle_, impl_->dim_, num_cols, rhs.data(), rhs_stride,
                                           solution.data(), solution_stride);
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

struct SparseSymbolicPattern::Impl {
    int dim_ = 0;
    bool valid_ = false;
    std::vector<long> col_starts_;
    std::vector<int> row_indices_;
    accelerate_sparse::SymbolicHandle* handle_ = nullptr;

    void release() {
        accelerate_sparse::destroy_symbolic(handle_);
        handle_ = nullptr;
        valid_ = false;
        dim_ = 0;
        col_starts_.clear();
        row_indices_.clear();
    }

    ~Impl() {
        release();
    }
};

SparseSymbolicPattern::SparseSymbolicPattern() : impl_(std::make_unique<Impl>()) {
}

SparseSymbolicPattern::~SparseSymbolicPattern() = default;

SparseSymbolicPattern::SparseSymbolicPattern(SparseSymbolicPattern&&) noexcept = default;

SparseSymbolicPattern& SparseSymbolicPattern::operator=(SparseSymbolicPattern&&) noexcept = default;

bool SparseSymbolicPattern::analyze(const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& pattern) {
    impl_->release();
    if (pattern.rows() != pattern.cols()) return false;
    if (pattern.rows() == 0) {
        impl_->valid_ = true;
        return true;
    }
    std::vector<long> col_starts;
    std::vector<int> row_indices;
    std::vector<double> values;
    if (!extract_lower_csc(pattern, col_starts, row_indices, values)) return false;

    const int dim = static_cast<int>(pattern.rows());
    accelerate_sparse::SymbolicHandle* handle =
        accelerate_sparse::analyze_ldlt_double(dim, col_starts.data(), row_indices.data());
    if (handle == nullptr) return false;
    impl_->dim_ = dim;
    impl_->col_starts_ = std::move(col_starts);
    impl_->row_indices_ = std::move(row_indices);
    impl_->handle_ = handle;
    impl_->valid_ = true;
    return true;
}

bool SparseSymbolicPattern::valid() const {
    return impl_->valid_;
}

struct SparseLdltSolver::Impl {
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

SparseLdltSolver::SparseLdltSolver() : impl_(std::make_unique<Impl>()) {
}

SparseLdltSolver::~SparseLdltSolver() = default;

SparseLdltSolver::SparseLdltSolver(SparseLdltSolver&&) noexcept = default;

SparseLdltSolver& SparseLdltSolver::operator=(SparseLdltSolver&&) noexcept = default;

bool SparseLdltSolver::compute(const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& matrix) {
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
        accelerate_sparse::factor_ldlt_double(dim, col_starts.data(), row_indices.data(), values.data());
    if (handle == nullptr) return false;
    impl_->dim_ = dim;
    impl_->handle_ = handle;
    impl_->ready_ = true;
    return true;
}

bool SparseLdltSolver::factorize(const SparseSymbolicPattern& pattern,
                                 const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& matrix) {
    impl_->release();
    if (!pattern.impl_->valid_) return false;
    if (matrix.rows() != matrix.cols() || matrix.rows() != pattern.impl_->dim_) return false;
    const int dim = pattern.impl_->dim_;
    if (dim == 0) {
        impl_->ready_ = true;
        return true;
    }
    std::vector<double> values;
    if (!extract_values_for_pattern(matrix, pattern.impl_->col_starts_, pattern.impl_->row_indices_, values)) {
        return false;
    }
    accelerate_sparse::FactorHandle* handle = accelerate_sparse::factor_ldlt_symbolic_double(
        pattern.impl_->handle_, dim, pattern.impl_->col_starts_.data(), pattern.impl_->row_indices_.data(),
        values.data());
    if (handle == nullptr) return false;
    impl_->dim_ = dim;
    impl_->handle_ = handle;
    impl_->ready_ = true;
    return true;
}

bool SparseLdltSolver::diagonal(Eigen::VectorXd& out) const {
    if (!impl_->ready_) return false;
    if (impl_->dim_ == 0) {
        out.resize(0);
        return true;
    }
    out.resize(impl_->dim_);
    accelerate_sparse::extract_ldlt_diagonal_double(impl_->handle_, impl_->dim_, out.data());
    return true;
}

bool SparseLdltSolver::log_determinant(double& logdet) const {
    Eigen::VectorXd diagonal_values;
    if (!diagonal(diagonal_values)) return false;
    double sum = 0.0;
    for (Eigen::Index idx = 0; idx < diagonal_values.size(); idx++) {
        // Natural IEEE results for a non-positive pivot: +0 gives -inf and a
        // negative pivot gives NaN, like Eigen::SimplicialLDLT::vectorD().
        sum += std::log(diagonal_values[idx]);
    }
    logdet = sum;
    return true;
}

bool SparseLdltSolver::solve(const Eigen::MatrixXd& rhs, Eigen::MatrixXd& solution) const {
    if (!impl_->ready_ || rhs.rows() != impl_->dim_) return false;
    if (rhs.cols() > static_cast<Eigen::Index>(std::numeric_limits<int>::max()) ||
        rhs.outerStride() > static_cast<Eigen::Index>(std::numeric_limits<int>::max())) {
        return false;
    }
    if (impl_->dim_ == 0 || rhs.cols() == 0) {
        solution.resize(impl_->dim_, rhs.cols());
        return true;
    }
    solution.resize(impl_->dim_, rhs.cols());
    if (solution.outerStride() > static_cast<Eigen::Index>(std::numeric_limits<int>::max())) return false;
    const int num_cols = static_cast<int>(rhs.cols());
    const int rhs_stride = static_cast<int>(rhs.outerStride());
    const int solution_stride = static_cast<int>(solution.outerStride());
    accelerate_sparse::solve_double_matrix(impl_->handle_, impl_->dim_, num_cols, rhs.data(), rhs_stride,
                                           solution.data(), solution_stride);
    return true;
}

bool SparseLdltSolver::solve(const Eigen::VectorXd& rhs, Eigen::VectorXd& solution) const {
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
