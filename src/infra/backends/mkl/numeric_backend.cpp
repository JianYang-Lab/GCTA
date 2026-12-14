#include "infra/numeric_backend.h"

#include "backends/openblas/runtime_override.h"

#include <string>

namespace numeric_backend {

DsyrkFunc dsyrk = &::dsyrk;
DgemmFunc dgemm = &::dgemm;
std::string current_name = "MKL";

void set_num_threads(int num_threads, bool explicit_request) {
    // Pin MKL explicitly only when the caller requested a thread count
    // (--threads or a valid OMP_NUM_THREADS); otherwise MKL keeps its own
    // MKL_NUM_THREADS/MKL_DYNAMIC defaults or follows OMP_NUM_THREADS=1.
    if (!explicit_request) return;
    ::MKL_Set_Dynamic(0);
    ::MKL_Set_Num_Threads(num_threads);
    detail::set_override_num_threads(num_threads);
}

} // namespace numeric_backend
