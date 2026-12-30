#pragma once

// Backend selection point for the symmetric operator.
#include "linalg/ExecutionContext.hpp"
#include "linalg/SymmetricOperator.hpp"

#include <memory>

namespace gcta_linalg {

/// Construct a symmetric operator from folded storage on the backend selected
/// by @p context (CPU by default; CUDA when built with GCTA_ENABLE_CUDA; Metal
/// on macOS, which supports FP32 operators only and throws for double).
/// Requesting an unavailable backend or invalid device fails loudly
/// instead of falling back to CPU. The buffers follow the folded contract:
/// $A=\begin{bmatrix}T&C^T\\C&B\end{bmatrix}$ split at $h=\lceil n/2\rceil$,
/// with $T$'s and $B$'s packed triangles in packed_triangles, $C$ in
/// cross_block, and $A$'s diagonal stored separately. Both `float` and `double`
/// are instantiated.
///
/// Folded storage and the iterative `BatchCG` path serve large-sample problems
/// whose full $n \times n$ matrix would not fit in memory: they halve the
/// symmetric storage and run the block products as Level-3 BLAS. Prefer
/// `gcta_linalg::cholesky_inverse` directly when full $N \times N$ memory is
/// available and an exact factorization or log-determinant is needed, as in
/// classic dense REML; folded storage plus iterative CG is approximate and can
/// be slower. Current production direct REML workflows use `cholesky_inverse`,
/// not `make_symmetric`.
/// @param[in] context Backend and execution parameters for constructing the operator.
/// @param[in] packed_triangles An $h \times h$ buffer with zero diagonal and odd-$n$ padding.
/// @param[in] cross_block An $h \times h$ buffer holding the bottom-by-top block.
/// @param[in] diagonal A length-$n$ vector holding each $A(i,i)$.
/// @return An immutable operator that owns the three moved buffers (or their device copies).
template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    const ExecutionContext& context,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal);

/// Convenience overload using the default CPU ExecutionContext.
template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal);

} // namespace gcta_linalg
