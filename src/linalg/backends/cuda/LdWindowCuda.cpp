#include "BackendHooks.h"
#include "CudaRuntime.h"

#include <omp.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace gcta_linalg {
namespace cuda {
namespace {

// Convert a column-major double window (rows x cols) to contiguous float in
// parallel on the host so the GPU upload and cuBLAS SGEMM/SSYRK run at full
// FP32 throughput (matching the float32 .zld storage format).
void cast_window_to_float(ConstMatrixView<double> src, std::vector<float>& dst) {
    const Eigen::Index rows = src.rows();
    const Eigen::Index cols = src.cols();
    dst.resize(static_cast<std::size_t>(rows) * static_cast<std::size_t>(cols));
    const Eigen::Index stride = src.outer_stride();
    const double* src_data = src.data();
    float* dst_data = dst.data();
    #pragma omp parallel for schedule(static)
    for (Eigen::Index col = 0; col < cols; ++col) {
        const double* in = src_data + col * stride;
        float* out = dst_data + static_cast<std::size_t>(col) * static_cast<std::size_t>(rows);
        for (Eigen::Index row = 0; row < rows; ++row) {
            out[row] = static_cast<float>(in[row]);
        }
    }
}

} // namespace

void compute_ld_window(const ExecutionContext& context, ConstMatrixView<double> current, ConstMatrixView<double> next,
                       double alpha, const std::vector<uint32_t>& band_sizes, const LdStripConsumer& on_strip) {
    select_device(context, "compute_ld_window(cuda)");
    const Eigen::Index nr = current.rows();
    const Eigen::Index nc1 = current.cols();
    if (nr == 0 || nc1 == 0) return;

    const Eigen::Index nc2 = next.cols();
    const int blas_nr = narrow_cublas_index(nr, "compute_ld_window(cuda)", "rows");
    const int blas_nc1 = narrow_cublas_index(nc1, "compute_ld_window(cuda)", "current_cols");
    const int blas_nc2 = narrow_cublas_index(nc2, "compute_ld_window(cuda)", "next_cols");

    // Determine how many markers from the next window are actually referenced.
    int max_need = 0;
    if (nc2 > 0) {
        for (Eigen::Index i = 0; i < nc1; ++i) {
            const uint32_t inside = static_cast<uint32_t>(nc1 - i);
            if (band_sizes[static_cast<std::size_t>(i)] > inside) {
                const uint32_t extra = std::min<uint32_t>(band_sizes[static_cast<std::size_t>(i)] - inside,
                                                          static_cast<uint32_t>(blas_nc2));
                max_need = std::max(max_need, static_cast<int>(extra));
            }
        }
    }

    // Upload current window (and the needed prefix of next window) ONCE to GPU
    // in FP32, then evaluate within-window SSYRK and cross-window SGEMM in VRAM.
    std::vector<float> host_cur;
    cast_window_to_float(current, host_cur);
    DeviceBuffer<float> dev_cur(nr * nc1, "compute_ld_window(cuda)");
    copy_host_to_device_2d(host_cur.data(), nr, dev_cur.data(), nr, nc1, "compute_ld_window(cuda)");

    DeviceBuffer<float> dev_next;
    if (max_need > 0) {
        std::vector<float> host_next;
        const ConstMatrixView<double> next_prefix(next.data(), nr, max_need, next.outer_stride());
        cast_window_to_float(next_prefix, host_next);
        dev_next = DeviceBuffer<float>(nr * max_need, "compute_ld_window(cuda)");
        copy_host_to_device_2d(host_next.data(), nr, dev_next.data(), nr, max_need, "compute_ld_window(cuda)");
    }

    cublasHandle_t handle = thread_cublas_handle(context.device_id);
    const float alpha_f = static_cast<float>(alpha);
    const float zero_f = 0.0f;

    // Choose strip width so output tiles fit comfortably in free VRAM even for
    // very dense chromosomes, while keeping a single SSYRK+SGEMM pass for
    // typical 1k-4k marker windows.
    const std::size_t free_bytes = available_device_bytes("compute_ld_window(cuda)");
    const std::size_t budget_bytes = (free_bytes / 4) * 3;
    const std::size_t per_col_bytes =
        checked_byte_count<float>(nc1 + max_need, "compute_ld_window(cuda)");
    const int max_strip =
        per_col_bytes > 0 ? static_cast<int>(std::max<std::size_t>(1, budget_bytes / per_col_bytes)) : blas_nc1;
    const int row_block = std::min(blas_nc1, std::max(1, std::min(max_strip, 4096)));

    DeviceBuffer<float> dev_within(static_cast<DeviceIndex>(row_block) * nc1, "compute_ld_window(cuda)");
    DeviceBuffer<float> dev_cross;
    if (max_need > 0) {
        dev_cross = DeviceBuffer<float>(static_cast<DeviceIndex>(row_block) * max_need, "compute_ld_window(cuda)");
    }

    std::vector<float> host_within(static_cast<std::size_t>(row_block) * static_cast<std::size_t>(nc1));
    std::vector<float> host_cross;
    if (max_need > 0) {
        host_cross.resize(static_cast<std::size_t>(row_block) * static_cast<std::size_t>(max_need));
    }

    for (int r0 = 0; r0 < blas_nc1; r0 += row_block) {
        const int br = std::min(row_block, blas_nc1 - r0);
        const int stride = blas_nc1 - r0;
        const float* dev_strip = dev_cur.data() + static_cast<std::size_t>(r0) * static_cast<std::size_t>(nr);

        // Lower-triangle SSYRK for the br x br diagonal block + SGEMM for tail.
        check_cublas(cublasSsyrk(handle, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, br, blas_nr, &alpha_f, dev_strip,
                                 blas_nr, &zero_f, dev_within.data(), stride),
                     "compute_ld_window(cuda): cublasSsyrk");
        if (stride > br) {
            const int tail = stride - br;
            const float* dev_tail = dev_strip + static_cast<std::size_t>(br) * static_cast<std::size_t>(nr);
            check_cublas(cublasSgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N, tail, br, blas_nr, &alpha_f, dev_tail, blas_nr,
                                     dev_strip, blas_nr, &zero_f, dev_within.data() + br, stride),
                         "compute_ld_window(cuda): cublasSgemm(within)");
        }
        copy_device_to_host_2d(dev_within.data(), host_within.data(), stride, stride, br,
                               "compute_ld_window(cuda): download within");

        int need = 0;
        if (max_need > 0) {
            for (int i = r0; i < r0 + br; ++i) {
                const uint32_t inside = static_cast<uint32_t>(blas_nc1 - i);
                if (band_sizes[static_cast<std::size_t>(i)] > inside) {
                    need = std::max(
                        need, static_cast<int>(std::min<uint32_t>(band_sizes[static_cast<std::size_t>(i)] - inside,
                                                                  static_cast<uint32_t>(max_need))));
                }
            }
        }
        if (need > 0) {
            check_cublas(cublasSgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N, need, br, blas_nr, &alpha_f, dev_next.data(),
                                     blas_nr, dev_strip, blas_nr, &zero_f, dev_cross.data(), need),
                         "compute_ld_window(cuda): cublasSgemm(cross)");
            copy_device_to_host_2d(dev_cross.data(), host_cross.data(), need, need, br,
                                   "compute_ld_window(cuda): download cross");
        }
        on_strip(r0, br, stride, need, host_within.data(), need > 0 ? host_cross.data() : nullptr);
    }
}

} // namespace cuda
} // namespace gcta_linalg
