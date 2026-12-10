#include "BackendHooks.h"
#include "CudaRuntime.h"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace gcta_linalg {
namespace cuda {
namespace {

template <typename Scalar>
void cublas_syrk_call(cublasHandle_t handle, int order, int inner, Scalar alpha, const Scalar* input, int lda,
                      Scalar beta, Scalar* output, int ldc) {
    if constexpr (std::is_same<Scalar, float>::value) {
        check_cublas(cublasSsyrk(handle, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, order, inner, &alpha, input, lda, &beta,
                                 output, ldc),
                     "syrk(cuda)");
    } else {
        check_cublas(cublasDsyrk(handle, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, order, inner, &alpha, input, lda, &beta,
                                 output, ldc),
                     "syrk(cuda)");
    }
}

template <typename Scalar>
void scale_lower_triangle_host(MatrixView<Scalar> output, Scalar beta) {
    const Eigen::Index order = output.rows();
    if (beta == Scalar(0)) {
        for (Eigen::Index col = 0; col < order; ++col) {
            for (Eigen::Index row = col; row < order; ++row) {
                output(row, col) = Scalar(0);
            }
        }
    } else if (beta != Scalar(1)) {
        for (Eigen::Index col = 0; col < order; ++col) {
            for (Eigen::Index row = col; row < order; ++row) {
                output(row, col) *= beta;
            }
        }
    }
}

// Copy only the lower triangle from a contiguous column-major host scratch
// buffer into the caller's possibly padded output view, leaving every entry in
// the strict upper triangle untouched (bit-identical to before the call).
template <typename Scalar>
void scatter_lower_triangle(const std::vector<Scalar>& dense_col_major, MatrixView<Scalar> output) {
    const Eigen::Index order = output.rows();
    for (Eigen::Index col = 0; col < order; ++col) {
        const Scalar* src_col = dense_col_major.data() + static_cast<std::size_t>(col) * static_cast<std::size_t>(order);
        Scalar* dst_col = output.data() + col * output.outer_stride();
        std::copy(src_col + col, src_col + order, dst_col + col);
    }
}

} // namespace

template <typename Scalar>
void syrk_lower(const ExecutionContext& context, ConstMatrixView<Scalar> input, MatrixView<Scalar> output,
                const Scalar alpha, const Scalar beta) {
    static_assert(std::is_same<Scalar, float>::value || std::is_same<Scalar, double>::value,
                  "the CUDA SYRK backend is instantiated for float and double only");
    select_device(context, "syrk(cuda)");

    const Eigen::Index order = input.rows();
    const Eigen::Index inner = input.cols();
    if (output.rows() != order || output.cols() != order) {
        throw std::invalid_argument("syrk: output must be square with the input's row count");
    }

    const int blas_order = narrow_cublas_index(order, "syrk", "order");
    const int blas_inner = narrow_cublas_index(inner, "syrk", "inner");
    (void)narrow_cublas_index(input.outer_stride(), "syrk", "input.outer_stride");
    (void)narrow_cublas_index(output.outer_stride(), "syrk", "output.outer_stride");

    if (order == 0) return;
    if (inner == 0) {
        scale_lower_triangle_host(output, beta);
        return;
    }

    cublasHandle_t handle = thread_cublas_handle(context.device_id);
    const std::size_t free_bytes = available_device_bytes("syrk(cuda)");
    const std::size_t budget_bytes = (free_bytes / 4) * 3;
    const std::size_t in_bytes = checked_byte_count<Scalar>(order * inner, "syrk(cuda)");
    const std::size_t out_bytes = checked_byte_count<Scalar>(order * order, "syrk(cuda)");

    if (in_bytes > budget_bytes || out_bytes > budget_bytes - in_bytes) {
        throw std::runtime_error("syrk(cuda): operands exceed available GPU memory (" +
                                 std::to_string((in_bytes + out_bytes) / (1024 * 1024)) + " MiB required, " +
                                 std::to_string(budget_bytes / (1024 * 1024)) + " MiB budget)");
    }

    DeviceBuffer<Scalar> device_input(order * inner, "syrk(cuda)");
    DeviceBuffer<Scalar> device_output(order * order, "syrk(cuda)");
    copy_host_to_device_2d(input.data(), input.outer_stride(), device_input.data(), order, inner, "syrk(cuda)");

    // Stage output through a contiguous host buffer so that:
    // 1. When beta != 0, only the lower triangle of host output is read (never
    //    touching uninitialized or sentinel upper-triangle entries).
    // 2. After cuBLAS returns, only the lower triangle is written back to the
    //    caller's view, keeping the strict upper triangle bit-identical.
    std::vector<Scalar> host_stage(static_cast<std::size_t>(order) * static_cast<std::size_t>(order), Scalar(0));
    if (beta != Scalar(0)) {
        for (Eigen::Index col = 0; col < order; ++col) {
            const Scalar* src_col = output.data() + col * output.outer_stride();
            Scalar* dst_col = host_stage.data() + static_cast<std::size_t>(col) * static_cast<std::size_t>(order);
            std::copy(src_col + col, src_col + order, dst_col + col);
        }
        copy_host_to_device_2d(host_stage.data(), order, device_output.data(), order, order, "syrk(cuda)");
    }

    cublas_syrk_call(handle, blas_order, blas_inner, alpha, device_input.data(), blas_order, beta, device_output.data(),
                     blas_order);
    copy_device_to_host_2d(device_output.data(), host_stage.data(), order, order, order, "syrk(cuda)");
    scatter_lower_triangle(host_stage, output);
}

template void syrk_lower<float>(const ExecutionContext&, ConstMatrixView<float>, MatrixView<float>, float, float);
template void syrk_lower<double>(const ExecutionContext&, ConstMatrixView<double>, MatrixView<double>, double, double);

} // namespace cuda
} // namespace gcta_linalg
