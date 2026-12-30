#pragma once

// Persistent partitioned GRM accumulator in gcta::linalg.
// Keeps the GRM output matrix resident on the selected backend across marker
// blocks (avoiding per-block D2H/H2D round-trips on CUDA) and exposes a single
// download into the caller's host buffer once all marker blocks finish.
#include "linalg/ExecutionContext.hpp"
#include "linalg/MatrixView.hpp"

#include <Eigen/Core>

#include <memory>

namespace gcta_linalg {

/// Backend-neutral accumulator for partitioned GRM construction.
///
/// The partition owns rows [part_first, part_first + part_rows) out of
/// total_samples = part_first + part_rows, stored in a column-major
/// part_rows x total_samples matrix whose columns [0, part_first) hold the
/// cross block (part_rows x part_first) and whose columns [part_first,
/// total_samples) hold the lower triangle of the part_rows x part_rows
/// diagonal block.
///
/// Each accumulate() call receives a contiguous column-major block of
/// standardized genotypes of shape total_samples x num_markers and adds:
///   - full lower triangle via SYRK when part_first == 0, or
///   - cross block via GEMM + diagonal lower triangle via SYRK when part_first > 0.
///
/// On CPU, the accumulator writes directly into the caller's host buffer
/// (via numeric_backend::dsyrk/dgemm when using the default CPU runtime override
/// or gcta_linalg::cpu kernels), staying bit-identical to legacy GRM v2.
/// On CUDA, the accumulator keeps the matrix resident in device memory across
/// all marker blocks and transfers it to host once in finish().
/// On Metal, accumulate() and finish() serialize internally on one fixed command
/// queue, so calls may migrate across threads or share one accumulator (the
/// accumulation order of concurrent calls is unspecified; call finish() once
/// after all accumulate() calls complete).
class PartitionedGrmAccumulator {
  public:
    virtual ~PartitionedGrmAccumulator();

    /// Accumulate one block of standardized genotypes of shape
    /// (part_first + part_rows) x num_markers into the partitioned GRM.
    /// @param[in] markers Column-major host view (rows == total_samples, cols == num_markers).
    virtual void accumulate(ConstMatrixView<double> markers) = 0;

    /// Copy the accumulated partitioned GRM (column-major part_rows x total_samples)
    /// into @p host_grm. Safe to call once after all accumulate() calls complete.
    virtual void finish(MatrixView<double> host_grm) = 0;
};

/// Create a partitioned GRM accumulator on the backend selected by @p context.
/// - CPU: zero-copy wrapper over @p host_grm (used directly on every accumulate()
///   and finish() is a no-op), using double-precision BLAS so CPU outputs stay
///   byte-identical to GCTA_LEGACY_REFERENCE and preserve GCTA_NUMERIC_BACKEND.
/// - CUDA: allocates device-resident accumulation buffer (FP32 compute for high
///   throughput on consumer/datacenter GPUs, widened to double in finish();
///   or FP64 when @p use_fp64_on_cuda is true). Fails loudly when GCTA_ENABLE_CUDA
///   is OFF or when the partition does not fit in free VRAM.
/// - Metal: FP32 accumulation on device through Metal Performance Shaders;
///   FP64 accumulation is not supported on Metal.
std::unique_ptr<PartitionedGrmAccumulator> make_partitioned_grm_accumulator(
    const ExecutionContext& context, Eigen::Index part_first, Eigen::Index part_rows, MatrixView<double> host_grm,
    bool use_fp64_on_cuda = false);

} // namespace gcta_linalg
