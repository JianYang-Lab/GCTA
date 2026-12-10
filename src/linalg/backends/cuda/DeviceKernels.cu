#include "CudaRuntime.h"

#include <cstdint>
#include <limits>
#include <stdexcept>

namespace gcta_linalg {
namespace cuda {
namespace {

template <typename Scalar>
__global__ void add_diagonal_scaled_kernel(const Scalar* diagonal, const Scalar* rhs, Scalar* output,
                                           std::int64_t rows, std::int64_t total_elements) {
    const std::int64_t idx =
        static_cast<std::int64_t>(blockIdx.x) * static_cast<std::int64_t>(blockDim.x) + threadIdx.x;
    if (idx < total_elements) {
        const std::int64_t row = idx % rows;
        output[idx] += diagonal[row] * rhs[idx];
    }
}

} // namespace

template <typename Scalar>
void launch_add_diagonal_scaled(const Scalar* diagonal, const Scalar* rhs, Scalar* output, DeviceIndex rows,
                                DeviceIndex cols) {
    if (rows <= 0 || cols <= 0) return;
    const std::int64_t total = static_cast<std::int64_t>(rows) * static_cast<std::int64_t>(cols);
    constexpr int BLOCK_SIZE = 256;
    const std::int64_t grid_size = (total + BLOCK_SIZE - 1) / BLOCK_SIZE;
    if (grid_size > static_cast<std::int64_t>(std::numeric_limits<unsigned int>::max())) {
        throw std::overflow_error("DeviceFolded(cuda): kernel grid size exceeds 32-bit CUDA launch limit");
    }
    add_diagonal_scaled_kernel<Scalar><<<static_cast<unsigned int>(grid_size), BLOCK_SIZE>>>(
        diagonal, rhs, output, static_cast<std::int64_t>(rows), total);
    check_cuda(cudaGetLastError(), "DeviceFolded(cuda): add_diagonal_scaled kernel");
}

template void launch_add_diagonal_scaled<float>(const float*, const float*, float*, DeviceIndex, DeviceIndex);
template void launch_add_diagonal_scaled<double>(const double*, const double*, double*, DeviceIndex, DeviceIndex);

} // namespace cuda
} // namespace gcta_linalg
