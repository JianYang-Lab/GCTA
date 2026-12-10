#include "BackendHooks.h"
#include "CudaRuntime.h"

#include <algorithm>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace gcta_linalg {
namespace cuda {
namespace {

template <typename Scalar>
void cublas_syrk_accum(cublasHandle_t handle, int order, int num_markers, const Scalar* markers, int lda,
                       Scalar* output, int ldc) {
    const Scalar alpha = Scalar(1);
    const Scalar beta = Scalar(1);
    if constexpr (std::is_same<Scalar, float>::value) {
        check_cublas(cublasSsyrk(handle, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, order, num_markers, &alpha, markers, lda,
                                 &beta, output, ldc),
                     "PartitionedGrmAccumulator(cuda): cublasSsyrk");
    } else {
        check_cublas(cublasDsyrk(handle, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, order, num_markers, &alpha, markers, lda,
                                 &beta, output, ldc),
                     "PartitionedGrmAccumulator(cuda): cublasDsyrk");
    }
}

template <typename Scalar>
void cublas_gemm_accum(cublasHandle_t handle, int part_rows, int cross_cols, int num_markers,
                       const Scalar* part_markers, int lda, const Scalar* all_markers, int ldb, Scalar* output,
                       int ldc) {
    const Scalar alpha = Scalar(1);
    const Scalar beta = Scalar(1);
    if constexpr (std::is_same<Scalar, float>::value) {
        check_cublas(cublasSgemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, part_rows, cross_cols, num_markers, &alpha,
                                 part_markers, lda, all_markers, ldb, &beta, output, ldc),
                     "PartitionedGrmAccumulator(cuda): cublasSgemm");
    } else {
        check_cublas(cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, part_rows, cross_cols, num_markers, &alpha,
                                 part_markers, lda, all_markers, ldb, &beta, output, ldc),
                     "PartitionedGrmAccumulator(cuda): cublasDgemm");
    }
}

// Device-resident partitioned GRM accumulator: keeps the part_rows x total_samples
// matrix in GPU memory across all marker blocks so each accumulate() uploads
// only the small total_samples x block_markers standardized genotype slice.
// FP32 accumulation (default on CUDA) delivers full GPU throughput while final
// GRM .grm.bin storage is float32; FP64 is selectable when double precision is
// explicitly requested.
template <typename Scalar>
class DevicePartitionedGrmAccumulator final : public PartitionedGrmAccumulator {
  public:
    DevicePartitionedGrmAccumulator(const ExecutionContext& context, Eigen::Index part_first, Eigen::Index part_rows)
        : device_id_(context.device_id),
          part_first_(part_first),
          part_rows_(part_rows),
          total_samples_(part_first + part_rows) {
        select_device(context, "PartitionedGrmAccumulator(cuda)");
        (void)narrow_cublas_index(part_first_, "PartitionedGrmAccumulator(cuda)", "part_first");
        (void)narrow_cublas_index(part_rows_, "PartitionedGrmAccumulator(cuda)", "part_rows");
        (void)narrow_cublas_index(total_samples_, "PartitionedGrmAccumulator(cuda)", "total_samples");

        const Eigen::Index grm_elements = part_rows_ * total_samples_;
        if (grm_elements == 0) return;

        const std::size_t grm_bytes = checked_byte_count<Scalar>(grm_elements, "PartitionedGrmAccumulator(cuda)");
        const std::size_t free_bytes = available_device_bytes("PartitionedGrmAccumulator(cuda)");
        // Reserve 15% of free VRAM for cuBLAS workspaces and marker block staging.
        const std::size_t budget_bytes = (free_bytes / 20) * 17;
        if (grm_bytes > budget_bytes) {
            throw std::runtime_error(
                "PartitionedGrmAccumulator(cuda): partitioned GRM requires " +
                std::to_string(grm_bytes / (1024 * 1024)) + " MiB of GPU memory (available budget: " +
                std::to_string(budget_bytes / (1024 * 1024)) +
                " MiB); increase --part total count so each partition fits in VRAM");
        }
        device_grm_ = DeviceBuffer<Scalar>(grm_elements, "PartitionedGrmAccumulator(cuda)");
        check_cuda(cudaMemset(device_grm_.data(), 0, grm_bytes), "PartitionedGrmAccumulator(cuda)");
    }

    void accumulate(ConstMatrixView<double> markers) override {
        if (markers.rows() != total_samples_) {
            throw std::invalid_argument("PartitionedGrmAccumulator(cuda): markers rows do not match total_samples");
        }
        if (part_rows_ == 0 || markers.cols() == 0) return;

        ExecutionContext ctx;
        ctx.backend = BackendKind::Cuda;
        ctx.device_id = device_id_;
        select_device(ctx, "PartitionedGrmAccumulator(cuda)");

        const Eigen::Index num_markers = markers.cols();
        const int blas_markers = narrow_cublas_index(num_markers, "PartitionedGrmAccumulator(cuda)", "num_markers");
        const int blas_total = static_cast<int>(total_samples_);
        const int blas_part = static_cast<int>(part_rows_);
        const int blas_first = static_cast<int>(part_first_);

        const Eigen::Index block_elements = total_samples_ * num_markers;
        if (device_markers_.size() < block_elements) {
            device_markers_ = DeviceBuffer<Scalar>(block_elements, "PartitionedGrmAccumulator(cuda)");
        }

        if constexpr (std::is_same<Scalar, float>::value) {
            // Convert the marker block from double to float on host (cheap,
            // O(N * block_markers)) before uploading to GPU.
            host_markers_float_.resize(static_cast<std::size_t>(block_elements));
            for (Eigen::Index col = 0; col < num_markers; ++col) {
                const double* src_col = markers.data() + col * markers.outer_stride();
                float* dst_col =
                    host_markers_float_.data() + static_cast<std::size_t>(col) * static_cast<std::size_t>(total_samples_);
                for (Eigen::Index row = 0; row < total_samples_; ++row) {
                    dst_col[row] = static_cast<float>(src_col[row]);
                }
            }
            copy_host_to_device_2d(host_markers_float_.data(), total_samples_, device_markers_.data(), total_samples_,
                                   num_markers, "PartitionedGrmAccumulator(cuda)");
        } else {
            copy_host_to_device_2d(markers.data(), markers.outer_stride(), device_markers_.data(), total_samples_,
                                   num_markers, "PartitionedGrmAccumulator(cuda)");
        }

        cublasHandle_t handle = thread_cublas_handle(device_id_);
        if (part_first_ == 0) {
            cublas_syrk_accum<Scalar>(handle, blas_total, blas_markers, device_markers_.data(), blas_total,
                                      device_grm_.data(), blas_part);
        } else {
            const Scalar* part_markers = device_markers_.data() + part_first_;
            cublas_gemm_accum<Scalar>(handle, blas_part, blas_first, blas_markers, part_markers, blas_total,
                                      device_markers_.data(), blas_total, device_grm_.data(), blas_part);
            Scalar* diag_start = device_grm_.data() + part_first_ * part_rows_;
            cublas_syrk_accum<Scalar>(handle, blas_part, blas_markers, part_markers, blas_total, diag_start, blas_part);
        }
    }

    void finish(MatrixView<double> host_grm) override {
        if (host_grm.rows() != part_rows_ || host_grm.cols() != total_samples_) {
            throw std::invalid_argument("PartitionedGrmAccumulator(cuda): host_grm shape does not match partition");
        }
        if (part_rows_ == 0 || total_samples_ == 0) return;

        ExecutionContext ctx;
        ctx.backend = BackendKind::Cuda;
        ctx.device_id = device_id_;
        select_device(ctx, "PartitionedGrmAccumulator(cuda)");

        if constexpr (std::is_same<Scalar, float>::value) {
            std::vector<float> host_float(static_cast<std::size_t>(part_rows_) *
                                          static_cast<std::size_t>(total_samples_));
            copy_device_to_host_2d(device_grm_.data(), host_float.data(), part_rows_, part_rows_, total_samples_,
                                   "PartitionedGrmAccumulator(cuda)");
            for (Eigen::Index col = 0; col < total_samples_; ++col) {
                const float* src_col =
                    host_float.data() + static_cast<std::size_t>(col) * static_cast<std::size_t>(part_rows_);
                double* dst_col = host_grm.data() + col * host_grm.outer_stride();
                for (Eigen::Index row = 0; row < part_rows_; ++row) {
                    dst_col[row] = static_cast<double>(src_col[row]);
                }
            }
        } else {
            copy_device_to_host_2d(device_grm_.data(), host_grm.data(), host_grm.outer_stride(), part_rows_,
                                   total_samples_, "PartitionedGrmAccumulator(cuda)");
        }
    }

  private:
    int device_id_ = 0;
    Eigen::Index part_first_ = 0;
    Eigen::Index part_rows_ = 0;
    Eigen::Index total_samples_ = 0;
    DeviceBuffer<Scalar> device_grm_;
    DeviceBuffer<Scalar> device_markers_;
    std::vector<float> host_markers_float_;
};

} // namespace

std::unique_ptr<PartitionedGrmAccumulator> make_partitioned_grm_accumulator(const ExecutionContext& context,
                                                                            Eigen::Index part_first,
                                                                            Eigen::Index part_rows, MatrixView<double>,
                                                                            bool use_fp64) {
    if (use_fp64) {
        return std::make_unique<DevicePartitionedGrmAccumulator<double>>(context, part_first, part_rows);
    }
    return std::make_unique<DevicePartitionedGrmAccumulator<float>>(context, part_first, part_rows);
}

} // namespace cuda
} // namespace gcta_linalg
