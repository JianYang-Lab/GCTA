#include "infra/numeric_backend.h"

#include "backends/openblas/runtime_override.h"

#include <string>

namespace numeric_backend {

DsyrkFunc dsyrk = &::dsyrk;
DgemmFunc dgemm = &::dgemm;
std::string current_name = "MKL";

void set_num_threads(int num_threads) {
    // 0 keeps the backend's own default (MKL_NUM_THREADS, MKL_DYNAMIC, the
    // OpenMP setting); a positive count pins MKL explicitly so --threads
    // controls BLAS work regardless of the caller's environment.
    if (num_threads <= 0) return;
    ::MKL_Set_Dynamic(0);
    ::MKL_Set_Num_Threads(num_threads);
    detail::set_override_num_threads(num_threads);
}

} // namespace numeric_backend
