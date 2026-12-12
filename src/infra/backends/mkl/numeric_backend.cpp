#include "infra/numeric_backend.h"

#include <string>

namespace numeric_backend {

DsyrkFunc dsyrk = &::dsyrk;
DgemmFunc dgemm = &::dgemm;
std::string current_name = "MKL";

void set_num_threads(int) {
}

} // namespace numeric_backend
