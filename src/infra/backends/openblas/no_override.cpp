#include "infra/numeric_backend.h"

namespace numeric_backend {
namespace detail {

// Builds without the OpenBLAS runtime override link this hook in place of
// src/infra/backends/openblas/runtime_loader.cpp, so initialize() calls the
// same entry point whichever file the combination table selected.
void apply_runtime_override() {
}

} // namespace detail
} // namespace numeric_backend
