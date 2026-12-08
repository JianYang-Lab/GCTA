#include "infra/numeric_backend.h"

#include "infra/fortran_blas.h"

#include <string>

namespace numeric_backend {

DsyrkFunc dsyrk = &::dsyrk_;
DgemmFunc dgemm = &::dgemm_;
std::string current_name = "SYSTEM";

} // namespace numeric_backend
