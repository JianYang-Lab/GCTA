#pragma once

// The numeric backend interface. The selected backend's declarations (the
// BLAS/LAPACK headers, the index type and the naming of the LAPACK routines)
// come from its private header through the generated
// infra/backend_selection.h, so no shared code selects a backend.
#include "infra/architecture.h"
#include "infra/backend_selection.h"

namespace numeric_backend {

using DsyrkFunc = void (*)(const char*, const char*, const int*, const int*,
                           const double*, const double*, const int*, const double*, double*, const int*);
using DgemmFunc = void (*)(const char*, const char*, const int*, const int*, const int*,
                           const double*, const double*, const int*, const double*, const int*,
                           const double*, double*, const int*);

extern DsyrkFunc dsyrk;
extern DgemmFunc dgemm;

void initialize();
void set_num_threads(int num_threads, bool explicit_request = true);

} // namespace numeric_backend
