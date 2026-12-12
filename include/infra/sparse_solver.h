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

bool sparse_spd_solve(const Eigen::SparseMatrix<double, Eigen::ColMajor, long long>& matrix,
                      const Eigen::VectorXd& rhs, Eigen::VectorXd& solution);
bool sparse_spd_solve(const Eigen::SparseMatrix<float, Eigen::ColMajor, long long>& matrix,
                      const Eigen::VectorXf& rhs, Eigen::VectorXf& solution);

} // namespace infra
