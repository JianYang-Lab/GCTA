#include "infra/numeric_backend.h"

#include "linalg/Gemm.h"

#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace gcta_linalg {
namespace {

#if GCTA_CPU_x86
// MKL's LP64 interface indexes with MKL_INT; the OpenBLAS fallback uses int.
using BlasIndex = MKL_INT;
#else
using BlasIndex = int;
#endif

/// Narrow a validated nonnegative size to the BLAS index type, refusing to
/// wrap around on LP64 overflow.
BlasIndex narrow_blas_index(Eigen::Index value, const char* name) {
    if (value > static_cast<Eigen::Index>(std::numeric_limits<BlasIndex>::max())) {
        throw std::overflow_error(std::string("gemm: ") + name + " exceeds the LP64 BLAS index range");
    }
    return static_cast<BlasIndex>(value);
}

CBLAS_TRANSPOSE cblas_transpose(Transpose transpose) {
    return transpose == Transpose::Yes ? CblasTrans : CblasNoTrans;
}

} // namespace

template <typename Scalar>
void gemm(const ExecutionContext& context, ConstMatrixView<Scalar> lhs, ConstMatrixView<Scalar> rhs,
          MatrixView<Scalar> output, const Transpose transpose_lhs, const Transpose transpose_rhs, const Scalar alpha,
          const Scalar beta) {
    static_assert(std::is_same<Scalar, float>::value || std::is_same<Scalar, double>::value,
                  "the CPU GEMM backend is instantiated for float and double only");
    if (context.num_threads < 0) {
        throw std::invalid_argument("gemm: context.num_threads must not be negative");
    }
    // Stored shapes: lhs is rows_lhs x inner_lhs and rhs rows_rhs x inner_rhs;
    // the operator applies the transposes and checks the inner geometry.
    const bool lhs_transposed = transpose_lhs == Transpose::Yes;
    const bool rhs_transposed = transpose_rhs == Transpose::Yes;
    const Eigen::Index product_rows = lhs_transposed ? lhs.cols() : lhs.rows();
    const Eigen::Index product_cols = rhs_transposed ? rhs.rows() : rhs.cols();
    const Eigen::Index inner_lhs = lhs_transposed ? lhs.rows() : lhs.cols();
    const Eigen::Index inner_rhs = rhs_transposed ? rhs.cols() : rhs.rows();
    if (inner_lhs != inner_rhs) {
        throw std::invalid_argument("gemm: inner dimensions of lhs and rhs disagree");
    }
    if (output.rows() != product_rows || output.cols() != product_cols) {
        throw std::invalid_argument("gemm: output shape does not match the product");
    }
    const BlasIndex blas_rows = narrow_blas_index(product_rows, "product_rows");
    const BlasIndex blas_cols = narrow_blas_index(product_cols, "product_cols");
    const BlasIndex blas_inner = narrow_blas_index(inner_lhs, "inner");
    const BlasIndex blas_lhs_stride = narrow_blas_index(lhs.outer_stride(), "lhs.outer_stride");
    const BlasIndex blas_rhs_stride = narrow_blas_index(rhs.outer_stride(), "rhs.outer_stride");
    const BlasIndex blas_output_stride = narrow_blas_index(output.outer_stride(), "output.outer_stride");
    // Column-major BLAS geometry; every size and stride is checked above.
    if constexpr (std::is_same<Scalar, float>::value) {
        cblas_sgemm(CblasColMajor, cblas_transpose(transpose_lhs), cblas_transpose(transpose_rhs), blas_rows,
                    blas_cols, blas_inner, alpha, lhs.data(), blas_lhs_stride, rhs.data(), blas_rhs_stride, beta,
                    output.data(), blas_output_stride);
    } else {
        cblas_dgemm(CblasColMajor, cblas_transpose(transpose_lhs), cblas_transpose(transpose_rhs), blas_rows,
                    blas_cols, blas_inner, alpha, lhs.data(), blas_lhs_stride, rhs.data(), blas_rhs_stride, beta,
                    output.data(), blas_output_stride);
    }
}

template void gemm<float>(const ExecutionContext&, ConstMatrixView<float>, ConstMatrixView<float>, MatrixView<float>,
                          Transpose, Transpose, float, float);
template void gemm<double>(const ExecutionContext&, ConstMatrixView<double>, ConstMatrixView<double>,
                           MatrixView<double>, Transpose, Transpose, double, double);

} // namespace gcta_linalg
