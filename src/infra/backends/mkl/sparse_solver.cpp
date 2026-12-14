#include "infra/sparse_solver.h"

#include <Eigen/SparseCholesky>

#include <algorithm>
#include <atomic>
#include <cstdint>

namespace infra {
namespace {

// Eigen's SimplicialLDLT only reports an exact zero pivot as NumericalIssue, so a
// matrix with an indefinite D would otherwise be accepted. Check D's inertia to
// honor the SPD contract (and match the Accelerate Cholesky backend).
template <typename Solver>
bool has_positive_pivots(const Solver& solver) {
    const auto pivots = solver.vectorD();
    for (Eigen::Index i = 0; i < pivots.size(); ++i) {
        if (!(pivots[i] > 0)) return false;
    }
    return true;
}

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
    if (solver.info() != Eigen::Success || !has_positive_pivots(solver)) return false;
    solution = solver.solve(rhs);
    return solver.info() == Eigen::Success;
}

using PatternMatrix = Eigen::SparseMatrix<double, Eigen::ColMajor, int>;

// Each analyzed pattern gets a process-unique id. The solver compares ids
// instead of addresses, so a destroyed pattern whose storage is reused cannot
// make it skip the analysis of a different structure.
std::uint64_t next_pattern_id() {
    static std::atomic<std::uint64_t> next_id{1};
    return next_id.fetch_add(1, std::memory_order_relaxed);
}

bool same_structure(const PatternMatrix& left, const PatternMatrix& right) {
    if (left.rows() != right.rows() || left.cols() != right.cols()) return false;
    if (!left.isCompressed() || !right.isCompressed()) return false;
    const Eigen::Index num_cols = left.cols();
    if (!std::equal(left.outerIndexPtr(), left.outerIndexPtr() + num_cols + 1, right.outerIndexPtr())) return false;
    const Eigen::Index num_entries = left.nonZeros();
    if (num_entries != right.nonZeros()) return false;
    if (num_entries == 0) return true;
    return std::equal(left.innerIndexPtr(), left.innerIndexPtr() + num_entries, right.innerIndexPtr());
}

// Every stored lower-triangle entry of matrix must be a structural entry of
// pattern. The scan is linear because the pattern copy keeps Eigen's storage
// order, which is not guaranteed to be sorted for hand-built matrices.
bool lower_entries_in_pattern(const PatternMatrix& matrix, const PatternMatrix& pattern) {
    const Eigen::Index num_cols = matrix.cols();
    for (Eigen::Index col = 0; col < num_cols; col++) {
        const int pattern_start = pattern.outerIndexPtr()[col];
        const int pattern_end = pattern.outerIndexPtr()[col + 1];
        for (PatternMatrix::InnerIterator it(matrix, col); it; ++it) {
            const int row = static_cast<int>(it.row());
            if (row < static_cast<int>(col)) continue;
            bool found = false;
            for (int idx = pattern_start; idx < pattern_end; idx++) {
                if (pattern.innerIndexPtr()[idx] == row) {
                    found = true;
                    break;
                }
            }
            if (!found) return false;
        }
    }
    return true;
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
    if (impl_->solver_.info() != Eigen::Success || !has_positive_pivots(impl_->solver_)) return false;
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

struct SparseSymbolicPattern::Impl {
    Eigen::Index dim_ = 0;
    bool valid_ = false;
    std::uint64_t id_ = 0;
    PatternMatrix pattern_;
};

SparseSymbolicPattern::SparseSymbolicPattern() : impl_(std::make_unique<Impl>()) {
}

SparseSymbolicPattern::~SparseSymbolicPattern() = default;

SparseSymbolicPattern::SparseSymbolicPattern(SparseSymbolicPattern&&) noexcept = default;

SparseSymbolicPattern& SparseSymbolicPattern::operator=(SparseSymbolicPattern&&) noexcept = default;

bool SparseSymbolicPattern::analyze(const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& pattern) {
    impl_->valid_ = false;
    impl_->dim_ = 0;
    impl_->id_ = 0;
    impl_->pattern_.resize(0, 0);
    if (pattern.rows() != pattern.cols()) return false;
    if (pattern.rows() == 0) {
        impl_->valid_ = true;
        impl_->id_ = next_pattern_id();
        return true;
    }
    impl_->pattern_ = pattern;
    impl_->pattern_.makeCompressed();
    impl_->dim_ = pattern.rows();
    impl_->valid_ = true;
    impl_->id_ = next_pattern_id();
    return true;
}

bool SparseSymbolicPattern::valid() const {
    return impl_->valid_;
}

struct SparseLdltSolver::Impl {
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double, Eigen::ColMajor, int>> solver_;
    std::uint64_t analyzed_pattern_id_ = 0;
    Eigen::Index dim_ = 0;
    bool ready_ = false;
};

SparseLdltSolver::SparseLdltSolver() : impl_(std::make_unique<Impl>()) {
}

SparseLdltSolver::~SparseLdltSolver() = default;

SparseLdltSolver::SparseLdltSolver(SparseLdltSolver&&) noexcept = default;

SparseLdltSolver& SparseLdltSolver::operator=(SparseLdltSolver&&) noexcept = default;

bool SparseLdltSolver::compute(const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& matrix) {
    impl_->ready_ = false;
    impl_->dim_ = 0;
    impl_->analyzed_pattern_id_ = 0;
    if (matrix.rows() != matrix.cols()) return false;
    if (matrix.rows() == 0) {
        impl_->ready_ = true;
        return true;
    }
    // Indefinite matrices are valid here: SimplicialLDLT reports only an exact
    // zero pivot, matching the Accelerate unpivoted LDLT backend.
    impl_->solver_.compute(matrix);
    if (impl_->solver_.info() != Eigen::Success) return false;
    impl_->dim_ = matrix.rows();
    impl_->ready_ = true;
    return true;
}

bool SparseLdltSolver::factorize(const SparseSymbolicPattern& pattern,
                                 const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& matrix) {
    impl_->ready_ = false;
    impl_->dim_ = 0;
    if (!pattern.impl_->valid_) {
        impl_->analyzed_pattern_id_ = 0;
        return false;
    }
    if (matrix.rows() != matrix.cols() || matrix.rows() != pattern.impl_->dim_) {
        impl_->analyzed_pattern_id_ = 0;
        return false;
    }
    if (pattern.impl_->dim_ == 0) {
        impl_->analyzed_pattern_id_ = 0;
        impl_->ready_ = true;
        return true;
    }
    if (same_structure(pattern.impl_->pattern_, matrix)) {
        if (impl_->analyzed_pattern_id_ != pattern.impl_->id_) {
            impl_->solver_.analyzePattern(matrix);
            if (impl_->solver_.info() != Eigen::Success) {
                impl_->analyzed_pattern_id_ = 0;
                return false;
            }
            impl_->analyzed_pattern_id_ = pattern.impl_->id_;
        }
        impl_->solver_.factorize(matrix);
        if (impl_->solver_.info() != Eigen::Success) return false;
    } else {
        // factorize() requires exactly the analyzed sparsity, so a matrix with
        // fewer stored entries (a zero variance component) takes compute().
        if (!lower_entries_in_pattern(matrix, pattern.impl_->pattern_)) {
            impl_->analyzed_pattern_id_ = 0;
            return false;
        }
        impl_->solver_.compute(matrix);
        impl_->analyzed_pattern_id_ = 0;
        if (impl_->solver_.info() != Eigen::Success) return false;
    }
    impl_->dim_ = matrix.rows();
    impl_->ready_ = true;
    return true;
}

bool SparseLdltSolver::diagonal(Eigen::VectorXd& out) const {
    if (!impl_->ready_) return false;
    if (impl_->dim_ == 0) {
        out.resize(0);
        return true;
    }
    out = impl_->solver_.vectorD();
    return true;
}

bool SparseLdltSolver::log_determinant(double& logdet) const {
    if (!impl_->ready_) return false;
    if (impl_->dim_ == 0) {
        logdet = 0.0;
        return true;
    }
    logdet = impl_->solver_.vectorD().array().log().sum();
    return true;
}

bool SparseLdltSolver::solve(const Eigen::MatrixXd& rhs, Eigen::MatrixXd& solution) const {
    if (!impl_->ready_ || rhs.rows() != impl_->dim_) return false;
    if (impl_->dim_ == 0 || rhs.cols() == 0) {
        solution.resize(impl_->dim_, rhs.cols());
        return true;
    }
    solution = impl_->solver_.solve(rhs);
    return impl_->solver_.info() == Eigen::Success;
}

bool SparseLdltSolver::solve(const Eigen::VectorXd& rhs, Eigen::VectorXd& solution) const {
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
