#include "infra/numeric_backend.h"

#include "backends/openblas/runtime_override.h"

#include <string>

namespace numeric_backend {

DsyrkFunc dsyrk = &::dsyrk;
DgemmFunc dgemm = &::dgemm;
std::string current_name = "MKL";

void set_num_threads(int num_threads) {
    // Pin MKL explicitly so --threads controls BLAS work regardless of the
    // caller's MKL_NUM_THREADS and MKL_DYNAMIC.
    ::MKL_Set_Dynamic(0);
    ::MKL_Set_Num_Threads(num_threads);
    detail::set_override_num_threads(num_threads);
}

} // namespace numeric_backend
