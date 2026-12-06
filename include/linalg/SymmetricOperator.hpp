#pragma once

// Linear-operator interface shared by every compute backend.
#include <Eigen/Dense>

#include <type_traits>

namespace gcta_linalg {

/// Symmetric $n \times n$ linear operator evaluated without exposing its storage.
/// Implementations own their storage and are immutable after construction; which
/// implementation is used is fixed when the program is linked, so callers never branch.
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
    template <typename Derived>
    Matrix apply(const Eigen::DenseBase<Derived>& rhs) const {
        if constexpr (std::is_same<Derived, Matrix>::value) {
            return apply_matrix(rhs.derived());
        } else {
            return apply_matrix(Matrix(rhs));
        }
    }

  private:
    /// Backend hook for a concrete right-hand side; the public apply feeds it.
    virtual Matrix apply_matrix(const Matrix& rhs) const = 0;
};

} // namespace gcta_linalg
