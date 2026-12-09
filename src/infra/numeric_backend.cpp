#include "infra/numeric_backend.h"

#include "infra/Logger.h"

#include "backends/openblas/runtime_override.h"

#include <string>

namespace numeric_backend {

// Defined once by the selected src/infra/backends/<backend>/numeric_backend.cpp;
// initialize() logs it from here, so the definition keeps external linkage.
extern std::string current_name;

void initialize() {
    static bool initialized = false;
    if (initialized) return;
    initialized = true;
    detail::apply_runtime_override();
    LOGGER.i(0, "GRM BLAS backend: " + current_name);
}

} // namespace numeric_backend
