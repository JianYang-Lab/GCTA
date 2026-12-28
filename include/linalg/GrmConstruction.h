#pragma once

// Backend-neutral GRM construction operators and marker-batch policy in
// gcta::linalg. Analysis supplies the mathematical product (or asks how many
// marker columns to feed a PartitionedGrmAccumulator per batch) and never
// branches on ExecutionContext::backend.
#include "linalg/ExecutionContext.hpp"
#include "linalg/MatrixView.hpp"

namespace gcta_linalg {

/// Which entries of the symmetric Gram product $\mathrm{output}=X X^T$ the
/// caller requires to be valid on return.
enum class GramOutput {
    /// Only the lower triangle is guaranteed valid on return; the strict upper
    /// triangle is unspecified and must not be read by the caller. Backends
    /// with native lower-triangle SYRK may compute only that triangle, while
    /// CPU evaluates full GEMM to preserve exact pinned-reference arithmetic.
    LowerTriangle,
    /// Both triangles of the full $N\times N$ product are written on every
    /// backend, even where a triangle-only kernel exists.
    FullMatrix,
};

/// Compute the FP32 symmetric Gram product $X X^T$ of an $N\times K$ matrix
/// @p input into caller-owned $N\times N$ square @p output, following the
/// @p triangles contract above.
///
/// Ownership: @p input and @p output are borrowed non-owning column-major host
/// views (padded outer strides allowed) that must not overlap; the caller owns
/// and keeps alive both buffers. The operator allocates no result storage and
/// takes no ownership; any device or scratch staging is owned internally by the
/// backend kernels and released before return.
///
/// Backend numerics belong to this Operator dispatch and are never selected by
/// the caller: CPU (`BackendKind::Cpu`, whether backed by MKL, the OpenBLAS
/// runtime override or Apple Accelerate) evaluates `gemm` ($X$ untransposed
/// times $X^T$) for both modes so pinned CPU GRM artifacts stay bit-identical.
/// CUDA and Metal evaluate `syrk_lower` for `GramOutput::LowerTriangle` and
/// `gemm` for `GramOutput::FullMatrix`. Both run with alpha = 1 and beta = 0
/// (overwrite semantics, never accumulating into prior `output` contents).
///
/// Errors (never a silent fallback to another backend):
/// - std::invalid_argument when `context.num_threads` is negative, when a GPU
///   `context.device_id` is negative, when `output` is not $N\times N$, or for
///   an unknown `context.backend`. `num_threads` is checked before `device_id`,
///   which is checked before shapes and backend availability.
/// - std::overflow_error when dimensions or strides exceed a backend's 32-bit
///   BLAS index range.
/// - std::runtime_error when the requested CUDA or Metal backend is not built,
///   no matching device is available, or the backend's memory budget rejects
///   the operands.
void gram_product(const ExecutionContext& context, ConstMatrixView<float> input, MatrixView<float> output,
                  GramOutput triangles);

/// Preferred number of marker columns per `PartitionedGrmAccumulator::accumulate()`
/// batch when building a GRM on @p context's backend: 128 on CPU (preserves
/// legacy BLAS block boundaries and CPU byte-identity) and 1024 on CUDA and
/// Metal (amortizes device transfers and kernel launches within backend staging
/// budgets). Callers size per-block host buffers by this width and pass it to
/// their marker loop directly, without branching on the backend.
///
/// Pure policy query: owns no state, allocates nothing, and performs no device
/// query, so it succeeds for CUDA and Metal even in builds without those
/// backends (device availability and `context.num_threads` / `device_id`
/// validation remain enforced by `make_partitioned_grm_accumulator` when the
/// accumulator is created). Throws std::invalid_argument only for an unknown
/// `context.backend` value outside Cpu, Cuda and Metal.
int partitioned_grm_marker_block_size(const ExecutionContext& context);

} // namespace gcta_linalg
