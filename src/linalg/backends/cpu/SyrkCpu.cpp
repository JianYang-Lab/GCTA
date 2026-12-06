#include "infra/numeric_backend.h"

#include "linalg/Syrk.h"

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
        throw std::overflow_error(std::string("syrk: ") + name + " exceeds the LP64 BLAS index range");
    }
    return static_cast<BlasIndex>(value);
}

} // namespace

template <typename Scalar>
void syrk_lower(const ExecutionContext& context, ConstMatrixView<Scalar> input, MatrixView<Scalar> output,
                const Scalar alpha, const Scalar beta) {
    static_assert(std::is_same<Scalar, float>::value || std::is_same<Scalar, double>::value,
                  "the CPU SYRK backend is instantiated for float and double only");
    if (context.num_threads < 0) {
        throw std::invalid_argument("syrk: context.num_threads must not be negative");
    }
    // Stored shapes: the input is N x K and the updated triangle is N x N.
    const Eigen::Index order = input.rows();
    const Eigen::Index inner = input.cols();
    if (output.rows() != order || output.cols() != order) {
        throw std::invalid_argument("syrk: output must be square with the input's row count");
    }
    const BlasIndex blas_order = narrow_blas_index(order, "order");
    const BlasIndex blas_inner = narrow_blas_index(inner, "inner");
    const BlasIndex blas_input_stride = narrow_blas_index(input.outer_stride(), "input.outer_stride");
    const BlasIndex blas_output_stride = narrow_blas_index(output.outer_stride(), "output.outer_stride");
    // Column-major BLAS geometry; every size and stride is checked above.
    if constexpr (std::is_same<Scalar, float>::value) {
        cblas_ssyrk(CblasColMajor, CblasLower, CblasNoTrans, blas_order, blas_inner, alpha, input.data(),
                    blas_input_stride, beta, output.data(), blas_output_stride);
    } else {
        cblas_dsyrk(CblasColMajor, CblasLower, CblasNoTrans, blas_order, blas_inner, alpha, input.data(),
                    blas_input_stride, beta, output.data(), blas_output_stride);
    }
}

template void syrk_lower<float>(const ExecutionContext&, ConstMatrixView<float>, MatrixView<float>, float, float);
template void syrk_lower<double>(const ExecutionContext&, ConstMatrixView<double>, MatrixView<double>, double, double);

} // namespace gcta_linalg
