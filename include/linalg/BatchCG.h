#pragma once

// Batched conjugate-gradient solver on the symmetric operator interface.
#include "linalg/SymmetricOperator.hpp"

#include <stdexcept>
#include <string>
#include <type_traits>

namespace gcta_linalg {

/// Distinguishes retryable CG failure from other runtime errors.
struct IterativeSolveFailure : std::runtime_error {
    explicit IterativeSolveFailure(const std::string& what_arg) : std::runtime_error(what_arg) {
    }
    explicit IterativeSolveFailure(const char* what_arg) : std::runtime_error(what_arg) {
    }
};

/// Batched conjugate-gradient solve of $Vx=b$ for a symmetric operator $V$.
class BatchCG {
  public:
    /// Solve $Vx=b$ with one independent CG recurrence per column of $b$.
    /// Initialization uses $x_0=b$ and $r_0=p_0=b-Vx_0$. With
    /// $\rho=r^Tr$, $\kappa=p^TVp$ and $\alpha=\rho/\kappa$, each update applies
    /// $x\leftarrow x+\alpha p$, $r\leftarrow r-\alpha Vp$ and
    /// $p\leftarrow r+(\rho^+/\rho)p$ in place. The recurrent product $Vp$
    /// is batched over the columns still iterating, while scalar recurrences
    /// remain independent. State vectors use the scalar type; norms and
    /// curvature dot products are accumulated in double.
    ///
    /// Recursive residuals use a $10^{-6}$ relative threshold. Before returning,
    /// directly recompute $b-Vx$ and require $\|b-Vx\|/\|b\|\le10^{-5}$ for
    /// every nonzero column. If this independent verification fails, restart from
    /// the direct residual instead of accepting a drifted recursive residual.
    /// Both precisions share these relative thresholds: they are tuned for
    /// float storage and conservative for double.
    /// @param[in] op Symmetric positive-definite operator $V$.
    /// @param[in] rhs Right-hand side, a matrix or any Eigen expression evaluating to
    ///        one with one row per analyzed sample; each column defines one system.
    ///        An expression is evaluated once.
    /// @param[in] initial_guess Optional starting point $x_0$; when null, $x_0=b$.
    ///        AI-REML passes the previous accepted trial's solutions, so later trials
    ///        need fewer steps for the same relative residual.
    /// @return The solution matrix $x=V^{-1}b$, with the same dimensions as $b$.
    /// @throws IterativeSolveFailure If curvature is nonpositive or nonfinite,
    ///         or convergence is not reached within 128 updates.
    template <typename Derived>
    static Eigen::Matrix<typename Derived::Scalar, Eigen::Dynamic, Eigen::Dynamic> solve(
        const SymmetricOperator<typename Derived::Scalar>& op, const Eigen::DenseBase<Derived>& rhs,
        const Eigen::Matrix<typename Derived::Scalar, Eigen::Dynamic, Eigen::Dynamic>* initial_guess = nullptr) {
        using Matrix = Eigen::Matrix<typename Derived::Scalar, Eigen::Dynamic, Eigen::Dynamic>;
        // A matrix passes through unchanged so that the solver's own copy is the only one.
        if constexpr (std::is_same<Derived, Matrix>::value) {
            return solve_matrix(op, rhs.derived(), initial_guess);
        } else {
            return solve_matrix(op, Matrix(rhs), initial_guess);
        }
    }

  private:
    /// Solve from a concrete right-hand side; instantiated for float and double in the source file.
    template <typename Scalar>
    static Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> solve_matrix(
        const SymmetricOperator<Scalar>& op, const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& rhs,
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>* initial_guess);
};

} // namespace gcta_linalg
