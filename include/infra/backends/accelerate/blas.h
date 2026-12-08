#pragma once

// The private declarations of the Accelerate backend, reached through the
// generated infra/backend_selection.h. Accelerate is used through its LP64
// interface, where every index is an int.

#include <cblas.h>
#include <clapack.h>

extern "C" {
// Accelerate's clapack.h declares no Fortran-style BLAS entry points, and both
// OpenBLAS's f77blas.h and Accelerate's own fortran_blas.h conflict with
// clapack.h or with Eigen's declarations. Declare only the two routines the
// project calls, with Eigen's prototypes (Eigen/src/misc/blas.h) so both can
// be visible in one translation unit.
int dsyrk_(const char*, const char*, const int*, const int*, const double*, const double*, const int*, const double*, double*, const int*);
int dgemm_(const char*, const char*, const int*, const int*, const int*, const double*, const double*, const int*, const double*, const int*, const double*, double*, const int*);
}

namespace numeric_backend {

// Accelerate's LP64 interface indexes with int.
using BlasIndex = int;

// LAPACK Cholesky factorization and inversion under their backend-neutral names.
// CLAPACK has been deprecated since macOS 13.3; the project keeps it as its
// LAPACK interface (the legacy callers use it directly), so the wrappers do not
// repeat the deprecation warning in every translation unit that includes them.
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
inline void potrf(char* uplo, BlasIndex* n, double* matrix, BlasIndex* lda, BlasIndex* info) {
    ::dpotrf_(uplo, n, matrix, lda, info);
}

inline void potri(char* uplo, BlasIndex* n, double* matrix, BlasIndex* lda, BlasIndex* info) {
    ::dpotri_(uplo, n, matrix, lda, info);
}
#pragma clang diagnostic pop

} // namespace numeric_backend
