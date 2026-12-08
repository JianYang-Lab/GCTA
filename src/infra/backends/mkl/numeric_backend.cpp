#include "infra/numeric_backend.h"

#include <string>

#if GCTA_CPU_x86
#include <mkl.h>

#endif

namespace numeric_backend {

DsyrkFunc dsyrk = &::dsyrk;
DgemmFunc dgemm = &::dgemm;
std::string current_name = "MKL";

} // namespace numeric_backend
