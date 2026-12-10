#include "BackendHooks.h"
#include "CudaRuntime.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace gcta_linalg {
namespace cuda {
namespace {

cublasOperation_t cublas_transpose(Transpose transpose) {
    return transpose == Transpose::Yes ? CUBLAS_OP_T : CUBLAS_OP_N;
}

template <typename Scalar>
void cublas_gemm_call(cublasHandle_t handle, cublasOperation_t op_lhs, cublasOperation_t op_rhs, int rows, int cols,
                      int inner, Scalar alpha, const Scalar* lhs, int lda, const Scalar* rhs, int ldb, Scalar beta,
                      Scalar* output, int ldc) {
    if constexpr (std::is_same<Scalar, float>::value) {
        check_cublas(cublasSgemm(handle, op_lhs, op_rhs, rows, cols, inner, &alpha, lhs, lda, rhs, ldb, &beta, output,
                                 ldc),
                     "gemm(cuda)");
    } else {
        check_cublas(cublasDgemm(handle, op_lhs, op_rhs, rows, cols, inner, &alpha, lhs, lda, rhs, ldb, &beta, output,
                                 ldc),
                     "gemm(cuda)");
    }
}

// Compute the number of output rows/columns per tile when the full operands do
// not fit in free VRAM. Keeps a headroom margin for cuBLAS workspace.
template <typename Scalar>
Eigen::Index choose_tile_extent(Eigen::Index total_extent, Eigen::Index other_extent, Eigen::Index inner,
                                std::size_t budget_bytes) {
    const std::size_t scalar_bytes = sizeof(Scalar);
    const std::size_t per_slice_elements =
        static_cast<std::size_t>(inner) + static_cast<std::size_t>(other_extent);
    if (per_slice_elements == 0) return total_extent;
    const std::size_t max_slices = budget_bytes / (per_slice_elements * scalar_bytes);
    if (max_slices == 0) return 0;
    return std::min(total_extent, static_cast<Eigen::Index>(max_slices));
}

template <typename Scalar>
void scale_host_output(MatrixView<Scalar> output, Scalar beta) {
    if (beta == Scalar(0)) {
        for (Eigen::Index col = 0; col < output.cols(); ++col) {
            for (Eigen::Index row = 0; row < output.rows(); ++row) {
                output(row, col) = Scalar(0);
            }
        }
    } else if (beta != Scalar(1)) {
        for (Eigen::Index col = 0; col < output.cols(); ++col) {
            for (Eigen::Index row = 0; row < output.rows(); ++row) {
                output(row, col) *= beta;
            }
        }
    }
}

template <typename Scalar>
void copy_submatrix_h2d(ConstMatrixView<Scalar> src, Eigen::Index row_offset, Eigen::Index col_offset,
                        Eigen::Index rows, Eigen::Index cols, Scalar* device_dst) {
    const Scalar* block_ptr = src.data() + col_offset * src.outer_stride() + row_offset;
    copy_host_to_device_2d(block_ptr, src.outer_stride(), device_dst, rows, cols, "gemm(cuda)");
}

template <typename Scalar>
void copy_submatrix_h2d_mut(MatrixView<Scalar> src, Eigen::Index row_offset, Eigen::Index col_offset, Eigen::Index rows,
                            Eigen::Index cols, Scalar* device_dst) {
    const Scalar* block_ptr = src.data() + col_offset * src.outer_stride() + row_offset;
    copy_host_to_device_2d(block_ptr, src.outer_stride(), device_dst, rows, cols, "gemm(cuda)");
}

template <typename Scalar>
void copy_submatrix_d2h(const Scalar* device_src, MatrixView<Scalar> dst, Eigen::Index row_offset,
                        Eigen::Index col_offset, Eigen::Index rows, Eigen::Index cols) {
    Scalar* block_ptr = dst.data() + col_offset * dst.outer_stride() + row_offset;
    copy_device_to_host_2d(device_src, block_ptr, dst.outer_stride(), rows, cols, "gemm(cuda)");
}

} // namespace

template <typename Scalar>
void gemm(const ExecutionContext& context, ConstMatrixView<Scalar> lhs, ConstMatrixView<Scalar> rhs,
          MatrixView<Scalar> output, const Transpose transpose_lhs, const Transpose transpose_rhs, const Scalar alpha,
          const Scalar beta) {
    static_assert(std::is_same<Scalar, float>::value || std::is_same<Scalar, double>::value,
                  "the CUDA GEMM backend is instantiated for float and double only");
    select_device(context, "gemm(cuda)");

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

    // Validate the full LP64 -> 32-bit cuBLAS bounds up front so oversized
    // requests fail identically to the CPU backend before any allocation.
    (void)narrow_cublas_index(product_rows, "gemm", "product_rows");
    (void)narrow_cublas_index(product_cols, "gemm", "product_cols");
    (void)narrow_cublas_index(inner_lhs, "gemm", "inner");
    (void)narrow_cublas_index(lhs.outer_stride(), "gemm", "lhs.outer_stride");
    (void)narrow_cublas_index(rhs.outer_stride(), "gemm", "rhs.outer_stride");
    (void)narrow_cublas_index(output.outer_stride(), "gemm", "output.outer_stride");

    if (product_rows == 0 || product_cols == 0) return;
    if (inner_lhs == 0) {
        scale_host_output(output, beta);
        return;
    }

    cublasHandle_t handle = thread_cublas_handle(context.device_id);
    const cublasOperation_t op_lhs = cublas_transpose(transpose_lhs);
    const cublasOperation_t op_rhs = cublas_transpose(transpose_rhs);

    const std::size_t free_bytes = available_device_bytes("gemm(cuda)");
    // Reserve 25% of free VRAM for cuBLAS workspaces and allocator overhead.
    const std::size_t budget_bytes = (free_bytes / 4) * 3;
    const std::size_t lhs_bytes = checked_byte_count<Scalar>(lhs.rows() * lhs.cols(), "gemm(cuda)");
    const std::size_t rhs_bytes = checked_byte_count<Scalar>(rhs.rows() * rhs.cols(), "gemm(cuda)");
    const std::size_t out_bytes = checked_byte_count<Scalar>(product_rows * product_cols, "gemm(cuda)");

    if (lhs_bytes <= budget_bytes && rhs_bytes <= budget_bytes - lhs_bytes &&
        out_bytes <= budget_bytes - lhs_bytes - rhs_bytes) {
        DeviceBuffer<Scalar> device_lhs(lhs.rows() * lhs.cols(), "gemm(cuda)");
        DeviceBuffer<Scalar> device_rhs(rhs.rows() * rhs.cols(), "gemm(cuda)");
        DeviceBuffer<Scalar> device_out(product_rows * product_cols, "gemm(cuda)");

        copy_host_to_device_2d(lhs.data(), lhs.outer_stride(), device_lhs.data(), lhs.rows(), lhs.cols(), "gemm(cuda)");
        copy_host_to_device_2d(rhs.data(), rhs.outer_stride(), device_rhs.data(), rhs.rows(), rhs.cols(), "gemm(cuda)");
        if (beta != Scalar(0)) {
            copy_host_to_device_2d(output.data(), output.outer_stride(), device_out.data(), product_rows, product_cols,
                                   "gemm(cuda)");
        }

        const int blas_rows = static_cast<int>(product_rows);
        const int blas_cols = static_cast<int>(product_cols);
        const int blas_inner = static_cast<int>(inner_lhs);
        const int lda = static_cast<int>(lhs.rows());
        const int ldb = static_cast<int>(rhs.rows());
        const int ldc = static_cast<int>(product_rows);
        cublas_gemm_call(handle, op_lhs, op_rhs, blas_rows, blas_cols, blas_inner, alpha, device_lhs.data(), lda,
                         device_rhs.data(), ldb, beta, device_out.data(), ldc);
        copy_device_to_host_2d(device_out.data(), output.data(), output.outer_stride(), product_rows, product_cols,
                               "gemm(cuda)");
        return;
    }

    // Out-of-core tiled path when the full matrices exceed free device memory:
    // tile across output rows and columns while streaming each tile's operands.
    Eigen::Index tile_rows = product_rows;
    Eigen::Index tile_cols = product_cols;
    // Start with a square-ish tile budget bounded by budget_bytes / 3 per buffer.
    const std::size_t per_buffer_budget = budget_bytes / 3;
    const Eigen::Index max_rows_for_lhs =
        choose_tile_extent<Scalar>(product_rows, 0, inner_lhs, per_buffer_budget);
    const Eigen::Index max_cols_for_rhs =
        choose_tile_extent<Scalar>(product_cols, 0, inner_lhs, per_buffer_budget);
    tile_rows = std::min(tile_rows, max_rows_for_lhs);
    tile_cols = std::min(tile_cols, max_cols_for_rhs);
    while (tile_rows > 0 && tile_cols > 0) {
        const std::size_t tile_lhs_bytes = checked_byte_count<Scalar>(tile_rows * inner_lhs, "gemm(cuda)");
        const std::size_t tile_rhs_bytes = checked_byte_count<Scalar>(tile_cols * inner_lhs, "gemm(cuda)");
        const std::size_t tile_out_bytes = checked_byte_count<Scalar>(tile_rows * tile_cols, "gemm(cuda)");
        if (tile_lhs_bytes <= budget_bytes && tile_rhs_bytes <= budget_bytes - tile_lhs_bytes &&
            tile_out_bytes <= budget_bytes - tile_lhs_bytes - tile_rhs_bytes) {
            break;
        }
        if (tile_rows >= tile_cols && tile_rows > 1) {
            tile_rows = (tile_rows + 1) / 2;
        } else if (tile_cols > 1) {
            tile_cols = (tile_cols + 1) / 2;
        } else {
            tile_rows = 0;
            break;
        }
    }
    if (tile_rows <= 0 || tile_cols <= 0) {
        throw std::runtime_error("gemm(cuda): insufficient GPU memory for even a single output tile");
    }

    DeviceBuffer<Scalar> device_lhs(tile_rows * inner_lhs, "gemm(cuda)");
    DeviceBuffer<Scalar> device_rhs(tile_cols * inner_lhs, "gemm(cuda)");
    DeviceBuffer<Scalar> device_out(tile_rows * tile_cols, "gemm(cuda)");

    for (Eigen::Index row0 = 0; row0 < product_rows; row0 += tile_rows) {
        const Eigen::Index cur_rows = std::min(tile_rows, product_rows - row0);
        const Eigen::Index lhs_block_rows = lhs_transposed ? inner_lhs : cur_rows;
        const Eigen::Index lhs_block_cols = lhs_transposed ? cur_rows : inner_lhs;
        const Eigen::Index lhs_row_offset = lhs_transposed ? 0 : row0;
        const Eigen::Index lhs_col_offset = lhs_transposed ? row0 : 0;
        copy_submatrix_h2d(lhs, lhs_row_offset, lhs_col_offset, lhs_block_rows, lhs_block_cols, device_lhs.data());

        for (Eigen::Index col0 = 0; col0 < product_cols; col0 += tile_cols) {
            const Eigen::Index cur_cols = std::min(tile_cols, product_cols - col0);
            const Eigen::Index rhs_block_rows = rhs_transposed ? cur_cols : inner_lhs;
            const Eigen::Index rhs_block_cols = rhs_transposed ? inner_lhs : cur_cols;
            const Eigen::Index rhs_row_offset = rhs_transposed ? col0 : 0;
            const Eigen::Index rhs_col_offset = rhs_transposed ? 0 : col0;
            copy_submatrix_h2d(rhs, rhs_row_offset, rhs_col_offset, rhs_block_rows, rhs_block_cols, device_rhs.data());

            if (beta != Scalar(0)) {
                copy_submatrix_h2d_mut(output, row0, col0, cur_rows, cur_cols, device_out.data());
            }
            cublas_gemm_call(handle, op_lhs, op_rhs, static_cast<int>(cur_rows), static_cast<int>(cur_cols),
                             static_cast<int>(inner_lhs), alpha, device_lhs.data(), static_cast<int>(lhs_block_rows),
                             device_rhs.data(), static_cast<int>(rhs_block_rows), beta, device_out.data(),
                             static_cast<int>(cur_rows));
            copy_submatrix_d2h(device_out.data(), output, row0, col0, cur_rows, cur_cols);
        }
    }
}

template void gemm<float>(const ExecutionContext&, ConstMatrixView<float>, ConstMatrixView<float>, MatrixView<float>,
                          Transpose, Transpose, float, float);
template void gemm<double>(const ExecutionContext&, ConstMatrixView<double>, ConstMatrixView<double>,
                           MatrixView<double>, Transpose, Transpose, double, double);

} // namespace cuda
} // namespace gcta_linalg
