#include "infra/numeric_backend.h"

#include <string>

namespace numeric_backend {

DsyrkFunc dsyrk = &::dsyrk;
DgemmFunc dgemm = &::dgemm;
std::string current_name = "MKL";

} // namespace numeric_backend
