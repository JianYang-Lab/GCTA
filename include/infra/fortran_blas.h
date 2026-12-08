#pragma once

#include "infra/numeric_backend.h"

#if !GCTA_CPU_x86
  #if defined(__APPLE__)
    #include "infra/backends/apple/fortran_blas.h"
  #else
    #include <f77blas.h>
  #endif
#endif
