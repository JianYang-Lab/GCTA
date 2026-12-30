#pragma once

// Backend-neutral batched correlation-block solver for sliding-window LD
// matrix construction (LD::calc_ld). Computes the within-window lower triangle
// (alpha * X1^T X1) and optional cross-window product (alpha * X2^T X1) in a
// single backend dispatch call:
// - CPU: double-precision BLAS (numeric_backend::syrk_call + gemm_call) in
//   cache-friendly 64-column strips, staying byte-identical to legacy output.
// - CUDA: uploads each window once in FP32 (matching the float .zld output
//   format) and evaluates SYRK + GEMM directly on device with cuBLAS, avoiding
//   per-strip PCIe re-uploads and consumer-GPU FP64 bottlenecks. Fails loudly
//   when GCTA_ENABLE_CUDA is OFF.
// - Metal: casts each window to FP32 and evaluates on the selected Metal device
//   through Metal Performance Shaders.
#include "linalg/ExecutionContext.hpp"
#include "linalg/MatrixView.hpp"

#include <cstdint>
#include <functional>
#include <vector>

namespace gcta_linalg {

/// Callback invoked for each row strip [row_start, row_start + block_rows) of
/// the current window with contiguous column-major float correlation tiles:
///   - within: (nc1 - row_start) x block_rows, lower triangle populated
///   - cross:  need x block_rows (nullptr when need == 0)
using LdStripConsumer = std::function<void(int row_start, int block_rows, int stride, int need, const float* within,
                                           const float* cross)>;

/// Compute sliding-window LD correlation blocks for current window @p current
/// (nr x nc1) and optional next window @p next (nr x nc2, empty when absent),
/// scaled by @p alpha, invoking @p on_strip in ascending marker order.
void compute_ld_window(const ExecutionContext& context, ConstMatrixView<double> current, ConstMatrixView<double> next,
                       double alpha, const std::vector<uint32_t>& band_sizes, const LdStripConsumer& on_strip);

} // namespace gcta_linalg
