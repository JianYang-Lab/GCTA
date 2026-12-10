#pragma once

// Backend selection point for the symmetric rank-k update.
#include "linalg/ExecutionContext.hpp"
#include "linalg/MatrixView.hpp"

namespace gcta_linalg {

/// Symmetric rank-k update of the lower triangle:
/// $\mathrm{lower}(\mathrm{output})=\alpha\,\mathrm{input}\,\mathrm{input}^T
/// +\beta\,\mathrm{lower}(\mathrm{output})$, with the input stored $N\times K$
/// and entered untransposed. The upper triangle of output is never read or
/// written: the caller decides what it holds. The function is declared here
/// and defined, instantiated for float and double only, by the backend selected
/// at run time from the ExecutionContext — the same dispatch as gemm — so
/// callers never branch on the backend.
///
/// All views are column-major host views with padded outer strides allowed.
/// The output must be square with the input's row count; a mismatch or a
/// negative context.num_threads throws std::invalid_argument. Sizes and
/// strides beyond the backend's LP64 BLAS index range throw
/// std::overflow_error before any BLAS call; nothing narrows silently. The
/// caller owns output: no result is allocated, and a zero inner dimension
/// leaves the lower triangle scaled by beta. The context is validated but
/// vendor BLAS threading keeps its existing process configuration
/// (MKL_NUM_THREADS and equivalents); ExecutionContext controls
/// Operator-owned OpenMP only.
template <typename Scalar>
void syrk_lower(const ExecutionContext& context, ConstMatrixView<Scalar> input, MatrixView<Scalar> output,
                Scalar alpha = Scalar(1), Scalar beta = Scalar(0));

} // namespace gcta_linalg
