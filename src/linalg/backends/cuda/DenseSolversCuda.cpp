#include "BackendHooks.h"
#include "CudaRuntime.h"

#include <cusolverDn.h>

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace gcta_linalg {
namespace cuda {
namespace {

const char* cusolver_status_name(cusolverStatus_t status) {
    switch (status) {
    case CUSOLVER_STATUS_SUCCESS:
        return "CUSOLVER_STATUS_SUCCESS";
    case CUSOLVER_STATUS_NOT_INITIALIZED:
        return "CUSOLVER_STATUS_NOT_INITIALIZED";
    case CUSOLVER_STATUS_ALLOC_FAILED:
        return "CUSOLVER_STATUS_ALLOC_FAILED";
    case CUSOLVER_STATUS_INVALID_VALUE:
        return "CUSOLVER_STATUS_INVALID_VALUE";
    case CUSOLVER_STATUS_ARCH_MISMATCH:
        return "CUSOLVER_STATUS_ARCH_MISMATCH";
    case CUSOLVER_STATUS_MAPPING_ERROR:
        return "CUSOLVER_STATUS_MAPPING_ERROR";
    case CUSOLVER_STATUS_EXECUTION_FAILED:
        return "CUSOLVER_STATUS_EXECUTION_FAILED";
    case CUSOLVER_STATUS_INTERNAL_ERROR:
        return "CUSOLVER_STATUS_INTERNAL_ERROR";
    case CUSOLVER_STATUS_MATRIX_TYPE_NOT_SUPPORTED:
        return "CUSOLVER_STATUS_MATRIX_TYPE_NOT_SUPPORTED";
    case CUSOLVER_STATUS_NOT_SUPPORTED:
        return "CUSOLVER_STATUS_NOT_SUPPORTED";
    case CUSOLVER_STATUS_ZERO_PIVOT:
        return "CUSOLVER_STATUS_ZERO_PIVOT";
    case CUSOLVER_STATUS_INVALID_LICENSE:
        return "CUSOLVER_STATUS_INVALID_LICENSE";
    default:
        return "CUSOLVER_STATUS_UNKNOWN";
    }
}

void check_cusolver(cusolverStatus_t status, const char* operation) {
    if (status == CUSOLVER_STATUS_SUCCESS) return;
    throw std::runtime_error(std::string(operation) + ": cuSOLVER error (" + cusolver_status_name(status) + ")");
}

class ThreadCusolverCache {
  public:
    struct Scratch {
        cusolverDnHandle_t handle_ = nullptr;
        DeviceBuffer<double> matrix_;
        DeviceBuffer<double> workspace_;
        DeviceBuffer<int> info_;
    };

    ~ThreadCusolverCache() {
        for (auto& entry : entries_) {
            entry.second.matrix_ = DeviceBuffer<double>{};
            entry.second.workspace_ = DeviceBuffer<double>{};
            entry.second.info_ = DeviceBuffer<int>{};
            if (entry.second.handle_ != nullptr) {
                (void)cusolverDnDestroy(entry.second.handle_);
            }
        }
    }

    Scratch& get(int device_id) {
        auto found = entries_.find(device_id);
        if (found != entries_.end()) {
            return found->second;
        }
        Scratch scratch;
        check_cusolver(cusolverDnCreate(&scratch.handle_), "cusolverDnCreate");
        scratch.info_ = DeviceBuffer<int>(1, "cusolverDnCreate: info");
        auto inserted = entries_.emplace(device_id, std::move(scratch));
        return inserted.first->second;
    }

  private:
    std::unordered_map<int, Scratch> entries_;
};

ThreadCusolverCache::Scratch& thread_cusolver_scratch(int device_id) {
    thread_local ThreadCusolverCache cache;
    return cache.get(device_id);
}

int read_device_info(const DeviceBuffer<int>& dev_info, const char* operation) {
    int host_info = 0;
    check_cuda(cudaMemcpy(&host_info, dev_info.data(), sizeof(int), cudaMemcpyDeviceToHost), operation);
    return host_info;
}

} // namespace

bool cholesky_inverse(const ExecutionContext& context, Eigen::MatrixXd& matrix, double& logdet) {
    select_device(context, "cholesky_inverse(cuda)");
    const Eigen::Index dim = matrix.rows();
    const int order = narrow_cublas_index(dim, "cholesky_inverse(cuda)", "dimension");
    if (order == 0) {
        logdet = 0.0;
        return true;
    }

    auto& scratch = thread_cusolver_scratch(context.device_id);
    cusolverDnHandle_t handle = scratch.handle_;

    const DeviceIndex matrix_elems = dim * dim;
    if (scratch.matrix_.size() < matrix_elems) {
        scratch.matrix_ = DeviceBuffer<double>(matrix_elems, "cholesky_inverse(cuda)");
    }
    DeviceBuffer<double>& device_matrix = scratch.matrix_;
    DeviceBuffer<int>& device_info = scratch.info_;
    copy_host_to_device_2d(matrix.data(), matrix.outerStride(), device_matrix.data(), dim, dim,
                           "cholesky_inverse(cuda)");

    int potrf_lwork = 0;
    check_cusolver(
        cusolverDnDpotrf_bufferSize(handle, CUBLAS_FILL_MODE_LOWER, order, device_matrix.data(), order, &potrf_lwork),
        "cholesky_inverse(cuda): potrf_bufferSize");
    int potri_lwork = 0;
    check_cusolver(
        cusolverDnDpotri_bufferSize(handle, CUBLAS_FILL_MODE_LOWER, order, device_matrix.data(), order, &potri_lwork),
        "cholesky_inverse(cuda): potri_bufferSize");

    const DeviceIndex lwork = potrf_lwork > potri_lwork ? potrf_lwork : potri_lwork;
    const DeviceIndex needed_work = lwork > 0 ? lwork : 1;
    if (scratch.workspace_.size() < needed_work) {
        scratch.workspace_ = DeviceBuffer<double>(needed_work, "cholesky_inverse(cuda)");
    }
    DeviceBuffer<double>& workspace = scratch.workspace_;

    check_cusolver(cusolverDnDpotrf(handle, CUBLAS_FILL_MODE_LOWER, order, device_matrix.data(), order, workspace.data(),
                                    potrf_lwork, device_info.data()),
                   "cholesky_inverse(cuda): potrf");
    const int potrf_info = read_device_info(device_info, "cholesky_inverse(cuda): potrf info");
    if (potrf_info < 0) {
        throw std::runtime_error("cholesky_inverse(cuda): invalid parameter in cusolverDnDpotrf (info=" +
                                 std::to_string(potrf_info) + ")");
    }
    if (potrf_info > 0) {
        // Matrix is not positive definite; leave caller's matrix untouched.
        return false;
    }

    // Extract diagonal of Cholesky factor L on host to compute logdet = sum(log(L_ii^2)).
    Eigen::VectorXd diag_l(dim);
    check_cuda(cudaMemcpy2D(diag_l.data(), sizeof(double), device_matrix.data(),
                            static_cast<std::size_t>(dim + 1) * sizeof(double), sizeof(double),
                            static_cast<std::size_t>(dim), cudaMemcpyDeviceToHost),
               "cholesky_inverse(cuda): copy diagonal");
    logdet = diag_l.array().square().log().sum();

    check_cusolver(cusolverDnDpotri(handle, CUBLAS_FILL_MODE_LOWER, order, device_matrix.data(), order, workspace.data(),
                                    potri_lwork, device_info.data()),
                   "cholesky_inverse(cuda): potri");
    const int potri_info = read_device_info(device_info, "cholesky_inverse(cuda): potri info");
    if (potri_info < 0) {
        throw std::runtime_error("cholesky_inverse(cuda): invalid parameter in cusolverDnDpotri (info=" +
                                 std::to_string(potri_info) + ")");
    }
    if (potri_info > 0) {
        return false;
    }

    copy_device_to_host_2d(device_matrix.data(), matrix.data(), matrix.outerStride(), dim, dim,
                           "cholesky_inverse(cuda)");
    matrix.triangularView<Eigen::Upper>() = matrix.transpose();
    return true;
}

SymmetricEigenResult symmetric_eigen(const ExecutionContext& context, const Eigen::MatrixXd& matrix) {
    select_device(context, "symmetric_eigen(cuda)");
    const Eigen::Index dim = matrix.rows();
    const int order = narrow_cublas_index(dim, "symmetric_eigen(cuda)", "dimension");
    SymmetricEigenResult result;
    if (order == 0) return result;

    auto& scratch = thread_cusolver_scratch(context.device_id);
    cusolverDnHandle_t handle = scratch.handle_;
    const DeviceIndex matrix_elems = dim * dim;
    if (scratch.matrix_.size() < matrix_elems) {
        scratch.matrix_ = DeviceBuffer<double>(matrix_elems, "symmetric_eigen(cuda)");
    }
    DeviceBuffer<double>& device_vectors = scratch.matrix_;
    DeviceBuffer<double> device_values(dim, "symmetric_eigen(cuda)");
    DeviceBuffer<int>& device_info = scratch.info_;

    copy_host_to_device_2d(matrix.data(), matrix.outerStride(), device_vectors.data(), dim, dim,
                           "symmetric_eigen(cuda)");

    int lwork = 0;
    check_cusolver(cusolverDnDsyevd_bufferSize(handle, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, order,
                                               device_vectors.data(), order, device_values.data(), &lwork),
                   "symmetric_eigen(cuda): syevd_bufferSize");
    const DeviceIndex needed_work = lwork > 0 ? lwork : 1;
    if (scratch.workspace_.size() < needed_work) {
        scratch.workspace_ = DeviceBuffer<double>(needed_work, "symmetric_eigen(cuda)");
    }
    DeviceBuffer<double>& workspace = scratch.workspace_;

    check_cusolver(cusolverDnDsyevd(handle, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, order,
                                    device_vectors.data(), order, device_values.data(), workspace.data(), lwork,
                                    device_info.data()),
                   "symmetric_eigen(cuda): syevd");
    const int syevd_info = read_device_info(device_info, "symmetric_eigen(cuda): syevd info");
    if (syevd_info != 0) {
        throw std::runtime_error("symmetric_eigen(cuda): cusolverDnDsyevd failed (info=" + std::to_string(syevd_info) +
                                 ")");
    }

    result.eigenvalues_.resize(dim);
    result.eigenvectors_.resize(dim, dim);
    check_cuda(cudaMemcpy(result.eigenvalues_.data(), device_values.data(),
                          checked_byte_count<double>(dim, "symmetric_eigen(cuda)"), cudaMemcpyDeviceToHost),
               "symmetric_eigen(cuda): copy eigenvalues");
    copy_device_to_host_2d(device_vectors.data(), result.eigenvectors_.data(), result.eigenvectors_.outerStride(), dim,
                           dim, "symmetric_eigen(cuda)");
    return result;
}

} // namespace cuda
} // namespace gcta_linalg
