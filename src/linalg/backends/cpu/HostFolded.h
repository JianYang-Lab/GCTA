#pragma once

// Host folded symmetric operator for memory-constrained large-sample iterative
// solves such as BatchCG, not the direct Cholesky REML paths that factor the
// full matrix when host RAM suffices.
#include "linalg/ExecutionContext.hpp"
#include "linalg/SymmetricOperator.hpp"

#include <utility>

namespace gcta_linalg {

/// Host symmetric operator backed by exact folded storage for a symmetric
/// $n \times n$ matrix of scalars @p Scalar, float or double. The representation
/// is lossless and uses $2h^2+n$ scalars rather than $n^2$, and multiplication
/// reconstructs each triangle logically without materializing $A$.
template <typename Scalar>
class HostFolded final : public SymmetricOperator<Scalar> {
  public:
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    /// Take ownership of folded storage for a symmetric $n \times n$ matrix.
    /// Split $A=\begin{bmatrix}T&C^T\\C&B\end{bmatrix}$ at $h=\lceil n/2\rceil$
    /// and $b=n-h$, with $T:h \times h$, $B:b \times b$ and $C:b \times h$.
    /// @param[in] packed_triangles An $h \times h$ buffer storing $T(i,j)$ for $i>j$
    ///            and $B(j,i)$ for $i<j<b$; its diagonal and odd-$n$ padding are zero.
    /// @param[in] cross_block An $h \times h$ buffer storing $C(i,j)$ for $i<b$.
    /// @param[in] diagonal A length-$n$ vector storing each $A(i,i)$ separately.
    HostFolded(Matrix&& packed_triangles, Matrix&& cross_block, Vector&& diagonal)
        : packed_triangles_(std::move(packed_triangles)),
          cross_block_(std::move(cross_block)),
          diagonal_(std::move(diagonal)) {
    }

    Eigen::Index size() const override {
        return diagonal_.size();
    }

  private:
    /// Multiply the folded matrix by $X=[X_T;X_B]$ without reconstructing $A$.
    /// The two output blocks are $TX_T+C^TX_B$ and $CX_T+BX_B$. Each 512-row
    /// panel owns disjoint output rows, so OpenMP writes do not race;
    /// selfadjointView supplies the triangle not stored explicitly.
    /// @param[in] mat Matrix $X$ with $n$ rows and any number of independent columns.
    /// @return The $n \times k$ product $AX$.
    Matrix apply_matrix(const Matrix& mat) const override;

    /// Context-aware multiply: a positive context.num_threads pins the OpenMP
    /// panel loop to that many threads and 0 keeps the omp_get_max_threads
    /// default; the public apply rejects negative counts before reaching the
    /// backend. The panel decomposition never depends on the thread count, so
    /// results are identical across thread configurations.
    /// @param[in] context Execution parameters for this call.
    /// @param[in] mat Matrix $X$ with $n$ rows and any number of independent columns.
    /// @return The $n \times k$ product $AX$.
    Matrix apply_matrix(const ExecutionContext& context, const Matrix& mat) const override;

    Matrix packed_triangles_;
    Matrix cross_block_;
    Vector diagonal_;
};

} // namespace gcta_linalg
