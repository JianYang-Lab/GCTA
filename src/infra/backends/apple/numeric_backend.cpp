#include "infra/numeric_backend.h"

#include "infra/backends/apple/fortran_blas.h"

#include <string>

namespace numeric_backend {

// The Apple prototypes return int like Eigen's declarations, but the
// Accelerate entry points are Fortran subroutines, so the DsyrkFunc and
// DgemmFunc types describe the real calling convention.
DsyrkFunc dsyrk = reinterpret_cast<DsyrkFunc>(&::dsyrk_);
DgemmFunc dgemm = reinterpret_cast<DgemmFunc>(&::dgemm_);
std::string current_name = "SYSTEM";

} // namespace numeric_backend
