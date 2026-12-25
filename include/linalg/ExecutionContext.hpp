#pragma once

// Per-call execution parameters shared by operators and kernels.

#include <string>

namespace gcta_linalg {

/// Compute backend selected for one operator or kernel call. CPU is always
/// linked and remains the default; CUDA (GCTA_ENABLE_CUDA) and Apple Metal/MPS
/// (GCTA_ENABLE_METAL) are optional GPU backends that fail loudly when
/// disabled or unsupported (never falling back silently).
enum class BackendKind {
    Cpu,
    Cuda,
    Metal,
};

/// Execution parameters for one operator or kernel call. The struct carries no
/// owned state so it stays cheap to pass by value.
struct ExecutionContext {
    /// Thread count for Operator-owned OpenMP regions: a positive value uses
    /// exactly that many threads; 0 uses the backend default (the
    /// omp_get_max_threads configuration, normally driven by OMP_NUM_THREADS);
    /// a negative value throws std::invalid_argument at the call site. Vendor
    /// BLAS threading (MKL_NUM_THREADS and equivalents) keeps its existing
    /// process configuration and is not changed by this field: the field
    /// controls Operator-owned OpenMP only.
    int num_threads = 0;

    /// Backend that executes the operator or kernel. Defaults to CPU so
    /// existing call sites stay bit-pinned to the CPU reference path.
    BackendKind backend = BackendKind::Cpu;

    /// Device index for GPU backends (ignored on CPU; a negative value on a
    /// GPU backend throws std::invalid_argument before any runtime call).
    int device_id = 0;
};

/// Checks that the backend of @p context can run, for a command to call before
/// it creates any output file: a request that fails here leaves only the log.
/// The CPU backend always passes. The CUDA and Metal backends throw when the
/// build lacks support for them, when the host has no matching GPU device, or
/// when the device id is out of range.
void require_backend(const ExecutionContext& context);

/// Name of the GPU device selected by @p context after the same context checks
/// as require_backend. CPU returns an empty string because the processor name
/// belongs to the host and is not queried by the operator layer. A GPU backend
/// that is not built or cannot select the device throws std::runtime_error; an
/// out-of-range GPU id or an unknown backend throws std::invalid_argument.
std::string device_name(const ExecutionContext& context);

} // namespace gcta_linalg
