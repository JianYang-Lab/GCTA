#include "infra/numeric_backend.h"

#include "backends/openblas/runtime_override.h"

#include <string>

namespace numeric_backend {

DsyrkFunc dsyrk = &::dsyrk;
DgemmFunc dgemm = &::dgemm;
std::string current_name = "MKL";

void set_num_threads(int num_threads) {
    const int threads = num_threads > 0 ? num_threads : 1;
    // Pin MKL explicitly so --threads controls BLAS work even when
    // MKL_NUM_THREADS or MKL_DYNAMIC is set in the caller environment.
    ::MKL_Set_Dynamic(0);
    ::MKL_Set_Num_Threads(threads);
    detail::set_override_num_threads(threads);
}

} // namespace numeric_backend
