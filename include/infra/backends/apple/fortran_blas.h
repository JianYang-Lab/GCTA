#pragma once

// Accelerate is the linked BLAS on Apple. Its clapack.h (through
// numeric_backend.h) declares no Fortran-style BLAS entry points, and both
// OpenBLAS's f77blas.h and Accelerate's own fortran_blas.h conflict with
// clapack.h or with Eigen's declarations. Declare only the two routines the
// project calls, with Eigen's prototypes (Eigen/src/misc/blas.h) so both can
// be visible in one translation unit.
extern "C" {
int dsyrk_(const char*, const char*, const int*, const int*, const double*, const double*, const int*, const double*, double*, const int*);
int dgemm_(const char*, const char*, const int*, const int*, const int*, const double*, const double*, const int*, const double*, const int*, const double*, double*, const int*);
}
