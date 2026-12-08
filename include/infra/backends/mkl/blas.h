#pragma once

// The private declarations of the MKL backend, reached through the generated
// infra/backend_selection.h. MKL is used through its LP64 interface, where
// every index is an int.

#include <mkl.h>

#include <type_traits>

namespace numeric_backend {

// MKL's LP64 interface indexes with MKL_INT.
using BlasIndex = MKL_INT;
static_assert(std::is_same<BlasIndex, int>::value, "the numeric_backend interface passes int indexes, which is MKL's LP64 interface");

// LAPACK Cholesky factorization and inversion under their backend-neutral names.
inline void potrf(char* uplo, BlasIndex* n, double* matrix, BlasIndex* lda, BlasIndex* info) {
    ::dpotrf(uplo, n, matrix, lda, info);
}

inline void potri(char* uplo, BlasIndex* n, double* matrix, BlasIndex* lda, BlasIndex* info) {
    ::dpotri(uplo, n, matrix, lda, info);
}

} // namespace numeric_backend
