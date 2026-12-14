#include "runtime_override.h"

namespace numeric_backend {
namespace detail {

// Builds without the OpenBLAS runtime override link this hook in place of
// runtime_loader.cpp, so initialize() calls the same entry point whichever
// file the combination table selected.
void apply_runtime_override() {
}

void set_override_num_threads(int) {
}

} // namespace detail
} // namespace numeric_backend
