#include "infra/numeric_backend.h"

#include "infra/Logger.h"

#include <string>

namespace numeric_backend {

// Defined once by the selected src/infra/backends/<backend>/numeric_backend.cpp;
// initialize() logs it from here, so the definition keeps external linkage.
extern std::string current_name;

namespace detail {

// The GCTA_NUMERIC_BACKEND runtime override. The combination table selects
// exactly one definition: src/infra/backends/openblas/runtime_loader.cpp where
// the OpenBLAS override exists (Linux with MKL on x86) and
// src/infra/backends/openblas/no_override.cpp everywhere else.
void apply_runtime_override();

} // namespace detail

void initialize() {
    static bool initialized = false;
    if (initialized) return;
    initialized = true;
    detail::apply_runtime_override();
    LOGGER.i(0, "GRM BLAS backend: " + current_name);
}

} // namespace numeric_backend
