#pragma once

// Linear-operator interface shared by every compute backend.
#include "linalg/ExecutionContext.hpp"
#include <Eigen/Dense>

#include <stdexcept>
#include <type_traits>

namespace gcta_linalg {

/// Symmetric $n \times n$ linear operator evaluated without exposing its storage.
/// Implementations own their storage and are immutable after construction; which
/// backend implementation is used is selected at run time from ExecutionContext::backend,
/// so callers never branch.
template <typename Scalar>
class SymmetricOperator {
    static_assert(std::is_floating_point<Scalar>::value, "SymmetricOperator requires a floating-point scalar");

  public:
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    virtual ~SymmetricOperator() = default;

    /// Row and column count $n$.
    virtual Eigen::Index size() const = 0;

    /// Evaluate $Y=AX$ for a column-major host matrix $X$ with $n$ rows and any
    /// number of columns. Backends transfer, block or distribute internally;
    /// callers only ever see host memory.
    /// @param[in] rhs Matrix $X$, or any Eigen expression evaluating to one. An
    ///        expression is evaluated once; a matrix is passed to the backend as is.
    /// @return The product $AX$ with the same column count as $X$.
    /// @throws std::invalid_argument If `rhs.rows()` differs from `size()`.
    template <typename Derived>
    Matrix apply(const Eigen::DenseBase<Derived>& rhs) const {
        if (rhs.rows() != size()) {
            throw std::invalid_argument("SymmetricOperator: rhs rows do not match operator size");
        }
        if constexpr (std::is_same<Derived, Matrix>::value) {
            return apply_matrix(rhs.derived());
        } else {
            return apply_matrix(Matrix(rhs));
        }
    }

    /// Context-aware evaluation with the same contract as apply(rhs): the
    /// context's thread count governs Operator-owned OpenMP regions; vendor
    /// BLAS threading keeps its process configuration. The default context
    /// behaves exactly like apply(rhs). A negative context.num_threads throws
    /// std::invalid_argument here, before any backend work, uniformly for
    /// implementations that override either backend hook.
    /// @param[in] context Execution parameters for this call.
    /// @param[in] rhs Matrix $X$, or any Eigen expression evaluating to one.
    /// @return The product $AX$ with the same column count as $X$.
    /// @throws std::invalid_argument If `context.num_threads` is negative or
    ///         `rhs.rows()` differs from `size()`.
    template <typename Derived>
    Matrix apply(const ExecutionContext& context, const Eigen::DenseBase<Derived>& rhs) const {
        if (context.num_threads < 0) {
            throw std::invalid_argument("SymmetricOperator: context.num_threads must not be negative");
        }
        if (rhs.rows() != size()) {
            throw std::invalid_argument("SymmetricOperator: rhs rows do not match operator size");
        }
        if constexpr (std::is_same<Derived, Matrix>::value) {
            return apply_matrix(context, rhs.derived());
        } else {
            return apply_matrix(context, Matrix(rhs));
        }
    }

  private:
    /// Backend hook for a concrete right-hand side; the public apply feeds it.
    virtual Matrix apply_matrix(const Matrix& rhs) const = 0;

    /// Context-aware backend hook. Operators that honor context.num_threads
    /// override it; every other implementation keeps this default, which
    /// ignores the context and delegates to the context-free hook above.
    virtual Matrix apply_matrix(const ExecutionContext&, const Matrix& rhs) const {
        return apply_matrix(rhs);
    }
};

} // namespace gcta_linalg
