#pragma once

// Device-resident CUDA folded symmetric operator for memory-constrained
// large-sample iterative solves such as BatchCG, not the direct Cholesky REML
// paths that factor the full matrix when RAM/VRAM suffices.
#include "CudaRuntime.h"

#include "linalg/ExecutionContext.hpp"
#include "linalg/SymmetricOperator.hpp"

namespace gcta_linalg {
namespace cuda {

/// CUDA symmetric operator backed by device-resident folded storage for a
/// symmetric $n \times n$ matrix of scalars @p Scalar (float or double).
/// Uploading packed_triangles, cross_block and diagonal once at construction
/// avoids repeated host-to-device copies across iterative solves such as
/// BatchCG: each apply transfers only the $n \times k$ right-hand side and
/// product.
template <typename Scalar>
class DeviceFolded final : public SymmetricOperator<Scalar> {
  public:
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    DeviceFolded(const ExecutionContext& context, Matrix&& packed_triangles, Matrix&& cross_block, Vector&& diagonal);

    Eigen::Index size() const override {
        return size_;
    }

  private:
    Matrix apply_matrix(const Matrix& mat) const override;
    Matrix apply_matrix(const ExecutionContext& context, const Matrix& mat) const override;

    int device_id_ = 0;
    Eigen::Index size_ = 0;
    Eigen::Index top_count_ = 0;
    Eigen::Index bottom_count_ = 0;
    DeviceBuffer<Scalar> device_packed_;
    DeviceBuffer<Scalar> device_cross_;
    DeviceBuffer<Scalar> device_diagonal_;
    // Reusable per-apply scratch buffers kept on the device so iterative
    // solvers such as BatchCG avoid cudaMalloc/cudaFree on every iteration.
    mutable DeviceBuffer<Scalar> scratch_x_top_;
    mutable DeviceBuffer<Scalar> scratch_y_top_;
    mutable DeviceBuffer<Scalar> scratch_x_bottom_;
    mutable DeviceBuffer<Scalar> scratch_y_bottom_;
};

} // namespace cuda
} // namespace gcta_linalg
