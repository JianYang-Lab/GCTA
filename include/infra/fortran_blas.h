#pragma once

// Kept for the legacy direct BLAS callers under src/analysis (ADR 0001). The
// Fortran-style entry points of the selected backend are declared by its
// private header, which infra/numeric_backend.h brings in.
#include "infra/numeric_backend.h"
