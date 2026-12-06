#pragma once

// Per-call execution parameters shared by operators and kernels.

namespace gcta_linalg {

/// Threading parameters for one operator or kernel call. The struct carries no
/// state beyond the requested thread count so it stays cheap to pass by value.
struct ExecutionContext {
    /// Thread count for Operator-owned OpenMP regions: a positive value uses
    /// exactly that many threads; 0 uses the backend default (the
    /// omp_get_max_threads configuration, normally driven by OMP_NUM_THREADS);
    /// a negative value throws std::invalid_argument at the call site. Vendor
    /// BLAS threading (MKL_NUM_THREADS and equivalents) keeps its existing
    /// process configuration and is not changed by this field: the field
    /// controls Operator-owned OpenMP only.
    int num_threads = 0;
};

} // namespace gcta_linalg
