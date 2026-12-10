#include "BackendHooks.h"
#include "CudaRuntime.h"
#include "DeviceFolded.h"

#include <stdexcept>
#include <type_traits>
#include <utility>

namespace gcta_linalg {
namespace cuda {
namespace {

template <typename Scalar>
void cublas_symm_left(cublasHandle_t handle, cublasFillMode_t uplo, int rows, int cols, Scalar alpha,
                      const Scalar* sym_matrix, int lda, const Scalar* rhs, int ldb, Scalar beta, Scalar* output,
                      int ldc) {
    if constexpr (std::is_same<Scalar, float>::value) {
        check_cublas(cublasSsymm(handle, CUBLAS_SIDE_LEFT, uplo, rows, cols, &alpha, sym_matrix, lda, rhs, ldb, &beta,
                                 output, ldc),
                     "DeviceFolded(cuda): cublasSsymm");
    } else {
        check_cublas(cublasDsymm(handle, CUBLAS_SIDE_LEFT, uplo, rows, cols, &alpha, sym_matrix, lda, rhs, ldb, &beta,
                                 output, ldc),
                     "DeviceFolded(cuda): cublasDsymm");
    }
}

template <typename Scalar>
void cublas_gemm_folded(cublasHandle_t handle, cublasOperation_t op_a, cublasOperation_t op_b, int rows, int cols,
                        int inner, Scalar alpha, const Scalar* lhs, int lda, const Scalar* rhs, int ldb, Scalar beta,
                        Scalar* output, int ldc) {
    if constexpr (std::is_same<Scalar, float>::value) {
        check_cublas(cublasSgemm(handle, op_a, op_b, rows, cols, inner, &alpha, lhs, lda, rhs, ldb, &beta, output, ldc),
                     "DeviceFolded(cuda): cublasSgemm");
    } else {
        check_cublas(cublasDgemm(handle, op_a, op_b, rows, cols, inner, &alpha, lhs, lda, rhs, ldb, &beta, output, ldc),
                     "DeviceFolded(cuda): cublasDgemm");
    }
}

} // namespace

template <typename Scalar>
DeviceFolded<Scalar>::DeviceFolded(const ExecutionContext& context, Matrix&& packed_triangles, Matrix&& cross_block,
                                   Vector&& diagonal)
    : device_id_(context.device_id),
      size_(diagonal.size()),
      top_count_(packed_triangles.rows()),
      bottom_count_(size_ - top_count_) {
    select_device(context, "DeviceFolded(cuda)");
    if (top_count_ != packed_triangles.cols() || cross_block.rows() != top_count_ ||
        cross_block.cols() != top_count_ || bottom_count_ < 0 || bottom_count_ > top_count_) {
        throw std::invalid_argument("DeviceFolded(cuda): inconsistent folded storage dimensions");
    }
    (void)narrow_cublas_index(size_, "DeviceFolded(cuda)", "size");
    (void)narrow_cublas_index(top_count_, "DeviceFolded(cuda)", "top_count");

    device_packed_ = DeviceBuffer<Scalar>(top_count_ * top_count_, "DeviceFolded(cuda)");
    device_cross_ = DeviceBuffer<Scalar>(top_count_ * top_count_, "DeviceFolded(cuda)");
    device_diagonal_ = DeviceBuffer<Scalar>(size_, "DeviceFolded(cuda)");

    copy_host_to_device_2d(packed_triangles.data(), packed_triangles.outerStride(), device_packed_.data(), top_count_,
                           top_count_, "DeviceFolded(cuda)");
    copy_host_to_device_2d(cross_block.data(), cross_block.outerStride(), device_cross_.data(), top_count_, top_count_,
                           "DeviceFolded(cuda)");
    copy_host_to_device_2d(diagonal.data(), size_, device_diagonal_.data(), size_, 1, "DeviceFolded(cuda)");
}

template <typename Scalar>
auto DeviceFolded<Scalar>::apply_matrix(const Matrix& mat) const -> Matrix {
    ExecutionContext context;
    context.backend = BackendKind::Cuda;
    context.device_id = device_id_;
    return apply_matrix(context, mat);
}

template <typename Scalar>
auto DeviceFolded<Scalar>::apply_matrix(const ExecutionContext& context, const Matrix& mat) const -> Matrix {
    if (mat.rows() != size_) {
        throw std::invalid_argument("DeviceFolded(cuda): rhs rows do not match operator size");
    }
    if (context.backend != BackendKind::Cuda && context.backend != BackendKind::Cpu) {
        throw std::invalid_argument("DeviceFolded(cuda): unknown backend");
    }
    // Always execute on the CUDA device where the folded matrix is resident.
    ExecutionContext exec_context = context;
    exec_context.backend = BackendKind::Cuda;
    exec_context.device_id = device_id_;
    select_device(exec_context, "DeviceFolded(cuda)");

    const Eigen::Index rhs_cols = mat.cols();
    Matrix product(size_, rhs_cols);
    if (size_ == 0 || rhs_cols == 0) return product;

    const int blas_top = narrow_cublas_index(top_count_, "DeviceFolded(cuda)", "top_count");
    const int blas_bottom = narrow_cublas_index(bottom_count_, "DeviceFolded(cuda)", "bottom_count");
    const int blas_cols = narrow_cublas_index(rhs_cols, "DeviceFolded(cuda)", "rhs_cols");

    cublasHandle_t handle = thread_cublas_handle(device_id_);

    // Split host X = [X_T; X_B] into reusable contiguous device scratch buffers
    // so iterative solves (e.g. BatchCG) avoid cudaMalloc/cudaFree per step.
    const Eigen::Index top_elements = top_count_ * rhs_cols;
    if (scratch_x_top_.size() < top_elements) {
        scratch_x_top_ = DeviceBuffer<Scalar>(top_elements, "DeviceFolded(cuda)");
        scratch_y_top_ = DeviceBuffer<Scalar>(top_elements, "DeviceFolded(cuda)");
    }
    copy_host_to_device_2d(mat.data(), mat.outerStride(), scratch_x_top_.data(), top_count_, rhs_cols,
                           "DeviceFolded(cuda)");

    // Top block: Y_T = T_lower_sym * X_T + C^T * X_B + diag_T .* X_T.
    // packed_triangles stores T in its strict lower triangle with zero diagonal,
    // so CUBLAS_FILL_MODE_LOWER evaluates the off-diagonal symmetric part of T.
    cublas_symm_left<Scalar>(handle, CUBLAS_FILL_MODE_LOWER, blas_top, blas_cols, Scalar(1), device_packed_.data(),
                             blas_top, scratch_x_top_.data(), blas_top, Scalar(0), scratch_y_top_.data(), blas_top);

    if (bottom_count_ > 0) {
        const Eigen::Index bottom_elements = bottom_count_ * rhs_cols;
        if (scratch_x_bottom_.size() < bottom_elements) {
            scratch_x_bottom_ = DeviceBuffer<Scalar>(bottom_elements, "DeviceFolded(cuda)");
            scratch_y_bottom_ = DeviceBuffer<Scalar>(bottom_elements, "DeviceFolded(cuda)");
        }
        copy_host_to_device_2d(mat.data() + top_count_, mat.outerStride(), scratch_x_bottom_.data(), bottom_count_,
                               rhs_cols, "DeviceFolded(cuda)");

        // Y_T += C^T * X_B (C occupies the top bottom_count_ rows of cross_block_).
        cublas_gemm_folded<Scalar>(handle, CUBLAS_OP_T, CUBLAS_OP_N, blas_top, blas_cols, blas_bottom, Scalar(1),
                                   device_cross_.data(), blas_top, scratch_x_bottom_.data(), blas_bottom, Scalar(1),
                                   scratch_y_top_.data(), blas_top);

        // Bottom block: Y_B = B_upper_sym * X_B + C * X_T + diag_B .* X_B.
        // packed_triangles stores B in its strict upper triangle (leading
        // bottom_count_ x bottom_count_ submatrix with zero diagonal).
        cublas_symm_left<Scalar>(handle, CUBLAS_FILL_MODE_UPPER, blas_bottom, blas_cols, Scalar(1),
                                 device_packed_.data(), blas_top, scratch_x_bottom_.data(), blas_bottom, Scalar(0),
                                 scratch_y_bottom_.data(), blas_bottom);
        cublas_gemm_folded<Scalar>(handle, CUBLAS_OP_N, CUBLAS_OP_N, blas_bottom, blas_cols, blas_top, Scalar(1),
                                   device_cross_.data(), blas_top, scratch_x_top_.data(), blas_top, Scalar(1),
                                   scratch_y_bottom_.data(), blas_bottom);

        launch_add_diagonal_scaled<Scalar>(device_diagonal_.data(), scratch_x_top_.data(), scratch_y_top_.data(),
                                           top_count_, rhs_cols);
        launch_add_diagonal_scaled<Scalar>(device_diagonal_.data() + top_count_, scratch_x_bottom_.data(),
                                           scratch_y_bottom_.data(), bottom_count_, rhs_cols);

        copy_device_to_host_2d(scratch_y_top_.data(), product.data(), product.outerStride(), top_count_, rhs_cols,
                               "DeviceFolded(cuda)");
        copy_device_to_host_2d(scratch_y_bottom_.data(), product.data() + top_count_, product.outerStride(),
                               bottom_count_, rhs_cols, "DeviceFolded(cuda)");
    } else {
        launch_add_diagonal_scaled<Scalar>(device_diagonal_.data(), scratch_x_top_.data(), scratch_y_top_.data(),
                                           top_count_, rhs_cols);
        copy_device_to_host_2d(scratch_y_top_.data(), product.data(), product.outerStride(), top_count_, rhs_cols,
                               "DeviceFolded(cuda)");
    }

    return product;
}

template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    const ExecutionContext& context,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal) {
    return std::make_unique<DeviceFolded<Scalar>>(context, std::move(packed_triangles), std::move(cross_block),
                                                  std::move(diagonal));
}

template class DeviceFolded<float>;
template class DeviceFolded<double>;

template std::unique_ptr<const SymmetricOperator<float>> make_symmetric<float>(
    const ExecutionContext&, Eigen::MatrixXf&&, Eigen::MatrixXf&&, Eigen::VectorXf&&);
template std::unique_ptr<const SymmetricOperator<double>> make_symmetric<double>(
    const ExecutionContext&, Eigen::MatrixXd&&, Eigen::MatrixXd&&, Eigen::VectorXd&&);

} // namespace cuda
} // namespace gcta_linalg
