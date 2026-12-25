#include "CudaRuntime.h"

#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace gcta_linalg {
namespace cuda {
namespace {

const char* cublas_status_name(cublasStatus_t status) {
    switch (status) {
    case CUBLAS_STATUS_SUCCESS:
        return "CUBLAS_STATUS_SUCCESS";
    case CUBLAS_STATUS_NOT_INITIALIZED:
        return "CUBLAS_STATUS_NOT_INITIALIZED";
    case CUBLAS_STATUS_ALLOC_FAILED:
        return "CUBLAS_STATUS_ALLOC_FAILED";
    case CUBLAS_STATUS_INVALID_VALUE:
        return "CUBLAS_STATUS_INVALID_VALUE";
    case CUBLAS_STATUS_ARCH_MISMATCH:
        return "CUBLAS_STATUS_ARCH_MISMATCH";
    case CUBLAS_STATUS_MAPPING_ERROR:
        return "CUBLAS_STATUS_MAPPING_ERROR";
    case CUBLAS_STATUS_EXECUTION_FAILED:
        return "CUBLAS_STATUS_EXECUTION_FAILED";
    case CUBLAS_STATUS_INTERNAL_ERROR:
        return "CUBLAS_STATUS_INTERNAL_ERROR";
    case CUBLAS_STATUS_NOT_SUPPORTED:
        return "CUBLAS_STATUS_NOT_SUPPORTED";
    case CUBLAS_STATUS_LICENSE_ERROR:
        return "CUBLAS_STATUS_LICENSE_ERROR";
    }
    return "CUBLAS_STATUS_UNKNOWN";
}

// One cuBLAS handle cache per thread keyed by device ID. Reusing the handle
// avoids paying tens of milliseconds of cublasCreate overhead on every call.
class ThreadCublasCache {
  public:
    ~ThreadCublasCache() {
        for (const auto& entry : handles_) {
            if (entry.second != nullptr) {
                (void)cublasDestroy(entry.second);
            }
        }
    }

    cublasHandle_t get(int device_id) {
        auto found = handles_.find(device_id);
        if (found != handles_.end()) {
            return found->second;
        }
        cublasHandle_t handle = nullptr;
        check_cublas(cublasCreate(&handle), "cublasCreate");
        const cublasStatus_t math_status = cublasSetMathMode(handle, CUBLAS_PEDANTIC_MATH);
        if (math_status != CUBLAS_STATUS_SUCCESS) {
            (void)cublasDestroy(handle);
            check_cublas(math_status, "cublasSetMathMode(CUBLAS_PEDANTIC_MATH)");
        }
        handles_.emplace(device_id, handle);
        return handle;
    }

  private:
    std::unordered_map<int, cublasHandle_t> handles_;
};

} // namespace

void check_cuda(cudaError_t status, const char* operation) {
    if (status == cudaSuccess) return;
    throw std::runtime_error(std::string(operation) + ": CUDA error (" + cudaGetErrorName(status) + "): " +
                             cudaGetErrorString(status));
}

void check_cublas(cublasStatus_t status, const char* operation) {
    if (status == CUBLAS_STATUS_SUCCESS) return;
    throw std::runtime_error(std::string(operation) + ": cuBLAS error (" + cublas_status_name(status) + ")");
}

void select_device(const ExecutionContext& context, const char* operation) {
    if (context.num_threads < 0) {
        throw std::invalid_argument(std::string(operation) + ": context.num_threads must not be negative");
    }
    if (context.device_id < 0) {
        throw std::invalid_argument(std::string(operation) + ": context.device_id must not be negative");
    }
    int device_count = 0;
    const cudaError_t count_status = cudaGetDeviceCount(&device_count);
    if (count_status != cudaSuccess) {
        check_cuda(count_status, operation);
    }
    if (device_count <= 0) {
        throw std::runtime_error(std::string(operation) + ": no CUDA device is available");
    }
    if (context.device_id >= device_count) {
        throw std::invalid_argument(std::string(operation) + ": context.device_id " +
                                    std::to_string(context.device_id) + " is out of range (available devices: " +
                                    std::to_string(device_count) + ")");
    }
    check_cuda(cudaSetDevice(context.device_id), operation);
}

cublasHandle_t thread_cublas_handle(int device_id) {
    thread_local ThreadCublasCache cache;
    return cache.get(device_id);
}

std::size_t available_device_bytes(const char* operation) {
    std::size_t free_bytes = 0;
    std::size_t total_bytes = 0;
    check_cuda(cudaMemGetInfo(&free_bytes, &total_bytes), operation);
    return free_bytes;
}

void require_backend(const ExecutionContext& context) {
    select_device(context, "--device cuda");
}

std::string device_name(const ExecutionContext& context) {
    select_device(context, "device_name");
    cudaDeviceProp properties{};
    check_cuda(cudaGetDeviceProperties(&properties, context.device_id), "cudaGetDeviceProperties");
    return std::string(properties.name);
}

} // namespace cuda
} // namespace gcta_linalg
