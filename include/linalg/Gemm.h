#pragma once

// Backend selection point for dense GEMM.
#include "linalg/ExecutionContext.hpp"
#include "linalg/MatrixView.hpp"

namespace gcta_linalg {

/// Whether a view enters a product as stored or as its transpose.
enum class Transpose { No,
                       Yes };

/// General matrix product with caller-owned output:
/// $\mathrm{output}=\alpha\,\mathrm{op}(\mathrm{lhs})\,\mathrm{op}(\mathrm{rhs})
/// +\beta\,\mathrm{output}$, where op is the identity or the transpose
/// selected by the Transpose flags. The function is declared here and defined,
/// instantiated for float and double only, by the backend selected at run time
/// from the ExecutionContext — the same dispatch as make_symmetric — so callers
/// never branch on the backend.
///
/// All views are column-major host views with padded outer strides allowed.
/// The shapes must satisfy $\mathrm{op}(\mathrm{lhs})\in\mathbb{R}^{m\times k}$,
/// $\mathrm{op}(\mathrm{rhs})\in\mathbb{R}^{k\times n}$ and
/// $\mathrm{output}\in\mathbb{R}^{m\times n}$; mismatches and a negative
/// context.num_threads throw std::invalid_argument. Sizes and strides beyond
/// the backend's LP64 BLAS index range throw std::overflow_error before any
/// BLAS call; nothing narrows silently. The caller owns output: no result is
/// allocated, and a zero inner dimension leaves output scaled by beta. The
/// context is validated but vendor BLAS threading keeps its existing process
/// configuration (MKL_NUM_THREADS and equivalents); ExecutionContext controls
/// Operator-owned OpenMP only.
template <typename Scalar>
void gemm(const ExecutionContext& context, ConstMatrixView<Scalar> lhs, ConstMatrixView<Scalar> rhs,
          MatrixView<Scalar> output, Transpose transpose_lhs = Transpose::No, Transpose transpose_rhs = Transpose::No,
          Scalar alpha = Scalar(1), Scalar beta = Scalar(0));

} // namespace gcta_linalg
