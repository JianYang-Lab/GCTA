#pragma once

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <memory>

namespace infra {

// Reusable sparse symmetric positive-definite solver (reads the lower triangle,
// matching Eigen::SimplicialLDLT's default). On MKL pairs this wraps
// Eigen::SimplicialLDLT so Linux pinned-reference outputs stay byte-identical;
// on macOS+Accelerate it uses Apple's supernodal SparseFactorizationCholesky
// with batched multi-RHS solves.
class SparseSpdSolver {
  public:
    SparseSpdSolver();
    ~SparseSpdSolver();
    SparseSpdSolver(SparseSpdSolver&&) noexcept;
    SparseSpdSolver& operator=(SparseSpdSolver&&) noexcept;
    SparseSpdSolver(const SparseSpdSolver&) = delete;
    SparseSpdSolver& operator=(const SparseSpdSolver&) = delete;

    bool compute(const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& matrix);
    bool solve(const Eigen::MatrixXd& rhs, Eigen::MatrixXd& solution) const;
    bool solve(const Eigen::VectorXd& rhs, Eigen::VectorXd& solution) const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// Symbolic stage of a sparse LDLT factorization: the elimination ordering and
// the factor workspace of one sparsity pattern, reusable by every numeric
// factorization of a matrix whose entries are a subset of the pattern. The
// subset rule is what makes the fastGWA REML grids cheap: a variance component
// that is zero drops structural entries, and the pattern still covers them.
class SparseSymbolicPattern {
  public:
    SparseSymbolicPattern();
    ~SparseSymbolicPattern();
    SparseSymbolicPattern(SparseSymbolicPattern&&) noexcept;
    SparseSymbolicPattern& operator=(SparseSymbolicPattern&&) noexcept;
    SparseSymbolicPattern(const SparseSymbolicPattern&) = delete;
    SparseSymbolicPattern& operator=(const SparseSymbolicPattern&) = delete;

    bool analyze(const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& pattern);
    bool valid() const;

  private:
    friend class SparseLdltSolver;
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// Sparse symmetric LDLT solver for possibly indefinite matrices (reads the
// lower triangle). On MKL pairs this wraps Eigen::SimplicialLDLT, so Linux
// pinned-reference outputs stay byte-identical; on macOS+Accelerate it uses
// Apple's supernodal SparseFactorizationLDLTUnpivoted with scaling disabled,
// which keeps det(A) a plain product of D, exactly like Eigen::SimplicialLDLT.
class SparseLdltSolver {
  public:
    SparseLdltSolver();
    ~SparseLdltSolver();
    SparseLdltSolver(SparseLdltSolver&&) noexcept;
    SparseLdltSolver& operator=(SparseLdltSolver&&) noexcept;
    SparseLdltSolver(const SparseLdltSolver&) = delete;
    SparseLdltSolver& operator=(const SparseLdltSolver&) = delete;

    bool compute(const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& matrix);
    bool factorize(const SparseSymbolicPattern& pattern,
                   const Eigen::SparseMatrix<double, Eigen::ColMajor, int>& matrix);
    bool diagonal(Eigen::VectorXd& out) const;
    bool log_determinant(double& logdet) const;
    bool solve(const Eigen::MatrixXd& rhs, Eigen::MatrixXd& solution) const;
    bool solve(const Eigen::VectorXd& rhs, Eigen::VectorXd& solution) const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

bool sparse_spd_solve(const Eigen::SparseMatrix<double, Eigen::ColMajor, long long>& matrix,
                      const Eigen::VectorXd& rhs, Eigen::VectorXd& solution);
bool sparse_spd_solve(const Eigen::SparseMatrix<float, Eigen::ColMajor, long long>& matrix,
                      const Eigen::VectorXf& rhs, Eigen::VectorXf& solution);

} // namespace infra
