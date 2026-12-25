#pragma once

// Shared CUDA runtime and cuBLAS helpers private to src/linalg/backends/cuda/.
#include "linalg/ExecutionContext.hpp"

#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>

namespace gcta_linalg {
namespace cuda {

using DeviceIndex = std::ptrdiff_t;

/// Validate common CUDA execution parameters and activate the requested device.
void select_device(const ExecutionContext& context, const char* operation);

/// Name of the CUDA device after select_device activates and validates it.
std::string device_name(const ExecutionContext& context);

/// Return the thread-local cuBLAS handle bound to the active device, configured
/// with CUBLAS_PEDANTIC_MATH so FP32 kernels keep strict IEEE precision.
cublasHandle_t thread_cublas_handle(int device_id);

/// Throw std::runtime_error with the CUDA runtime error name on failure.
void check_cuda(cudaError_t status, const char* operation);

/// Throw std::runtime_error with the cuBLAS status name on failure.
void check_cublas(cublasStatus_t status, const char* operation);

/// Narrow a validated nonnegative index to 32-bit int for cuBLAS,
/// throwing std::overflow_error before any narrowing occurs.
inline int narrow_cublas_index(DeviceIndex value, const char* operation, const char* name) {
    if (value > static_cast<DeviceIndex>(std::numeric_limits<int>::max())) {
        throw std::overflow_error(std::string(operation) + ": " + name + " exceeds the 32-bit cuBLAS index range");
    }
    return static_cast<int>(value);
}

/// Checked byte size for a count of Scalar elements.
template <typename Scalar>
std::size_t checked_byte_count(DeviceIndex elements, const char* operation) {
    if (elements < 0) {
        throw std::invalid_argument(std::string(operation) + ": element count must not be negative");
    }
    const std::size_t count = static_cast<std::size_t>(elements);
    if (count > std::numeric_limits<std::size_t>::max() / sizeof(Scalar)) {
        throw std::overflow_error(std::string(operation) + ": allocation byte count overflows size_t");
    }
    return count * sizeof(Scalar);
}

/// RAII owner for a single CUDA device allocation.
template <typename Scalar>
class DeviceBuffer {
  public:
    DeviceBuffer() = default;

    explicit DeviceBuffer(DeviceIndex elements, const char* operation) {
        if (elements == 0) return;
        const std::size_t bytes = checked_byte_count<Scalar>(elements, operation);
        void* raw = nullptr;
        check_cuda(cudaMalloc(&raw, bytes), operation);
        data_ = static_cast<Scalar*>(raw);
        size_ = elements;
    }

    ~DeviceBuffer() {
        if (data_ != nullptr) {
            // Destructors must never throw; ignore cleanup status after the
            // CUDA driver may already be tearing down at process exit.
            (void)cudaFree(data_);
        }
    }

    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;

    DeviceBuffer(DeviceBuffer&& other) noexcept : data_(other.data_), size_(other.size_) {
        other.data_ = nullptr;
        other.size_ = 0;
    }

    DeviceBuffer& operator=(DeviceBuffer&& other) noexcept {
        if (this != &other) {
            if (data_ != nullptr) (void)cudaFree(data_);
            data_ = other.data_;
            size_ = other.size_;
            other.data_ = nullptr;
            other.size_ = 0;
        }
        return *this;
    }

    Scalar* data() {
        return data_;
    }

    const Scalar* data() const {
        return data_;
    }

    DeviceIndex size() const {
        return size_;
    }

  private:
    Scalar* data_ = nullptr;
    DeviceIndex size_ = 0;
};

/// Copy a possibly padded column-major host matrix into contiguous column-major
/// device memory of shape rows x cols (leading dimension = rows).
template <typename Scalar>
void copy_host_to_device_2d(const Scalar* host_data, DeviceIndex host_stride, Scalar* device_data, DeviceIndex rows,
                            DeviceIndex cols, const char* operation) {
    if (rows == 0 || cols == 0) return;
    const std::size_t row_bytes = checked_byte_count<Scalar>(rows, operation);
    const std::size_t host_pitch = checked_byte_count<Scalar>(host_stride, operation);
    check_cuda(cudaMemcpy2D(device_data, row_bytes, host_data, host_pitch, row_bytes, static_cast<std::size_t>(cols),
                            cudaMemcpyHostToDevice),
               operation);
}

/// Copy a contiguous column-major device matrix of shape rows x cols into a
/// possibly padded column-major host matrix.
template <typename Scalar>
void copy_device_to_host_2d(const Scalar* device_data, Scalar* host_data, DeviceIndex host_stride, DeviceIndex rows,
                            DeviceIndex cols, const char* operation) {
    if (rows == 0 || cols == 0) return;
    const std::size_t row_bytes = checked_byte_count<Scalar>(rows, operation);
    const std::size_t host_pitch = checked_byte_count<Scalar>(host_stride, operation);
    check_cuda(cudaMemcpy2D(host_data, host_pitch, device_data, row_bytes, row_bytes, static_cast<std::size_t>(cols),
                            cudaMemcpyDeviceToHost),
               operation);
}

/// Query free device memory in bytes on the currently selected CUDA device.
std::size_t available_device_bytes(const char* operation);

/// Launch the device kernel that adds diagonal(row) * rhs(row, col) to
/// output(row, col) in place for a contiguous column-major rows x cols matrix.
template <typename Scalar>
void launch_add_diagonal_scaled(const Scalar* diagonal, const Scalar* rhs, Scalar* output, DeviceIndex rows,
                                DeviceIndex cols);

} // namespace cuda
} // namespace gcta_linalg
