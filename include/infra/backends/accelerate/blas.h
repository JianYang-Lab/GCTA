#pragma once

// The private declarations of the Accelerate backend, reached through the
// generated infra/backend_selection.h. Accelerate is used through its LP64
// interface, where every index is an int.

#include <cblas.h>
#include <clapack.h>

extern "C" {
// Accelerate's clapack.h declares no Fortran-style BLAS entry points, and both
// OpenBLAS's f77blas.h and Accelerate's own fortran_blas.h conflict with
// clapack.h or with Eigen's declarations. Declare only the routines the
// project calls, with Eigen's prototypes (Eigen/src/misc/blas.h) so both can
// be visible in one translation unit.
int dgemv_(const char*, const int*, const int*, const double*, const double*, const int*, const double*, const int*, const double*, double*, const int*);
int dsyrk_(const char*, const char*, const int*, const int*, const double*, const double*, const int*, const double*, double*, const int*);
int dgemm_(const char*, const char*, const int*, const int*, const int*, const double*, const double*, const int*, const double*, const int*, const double*, double*, const int*);
}

namespace numeric_backend {

// Accelerate's LP64 interface indexes with int.
using BlasIndex = int;

// LAPACK and Fortran-style BLAS routines under their backend-neutral names.
// CLAPACK has been deprecated since macOS 13.3; the project keeps it as its
// LAPACK interface, so the wrappers suppress the deprecation warning locally.
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
inline void potrf(char* uplo, BlasIndex* order, double* matrix, BlasIndex* lda, BlasIndex* info) {
    ::dpotrf_(uplo, order, matrix, lda, info);
}

inline void potri(char* uplo, BlasIndex* order, double* matrix, BlasIndex* lda, BlasIndex* info) {
    ::dpotri_(uplo, order, matrix, lda, info);
}

inline void getrf(BlasIndex* rows, BlasIndex* cols, double* matrix, BlasIndex* lda, BlasIndex* ipiv,
                  BlasIndex* info) {
    ::dgetrf_(rows, cols, matrix, lda, ipiv, info);
}

inline void getri(BlasIndex* order, double* matrix, BlasIndex* lda, BlasIndex* ipiv, double* work,
                  BlasIndex* lwork, BlasIndex* info) {
    ::dgetri_(order, matrix, lda, ipiv, work, lwork, info);
}

inline void geqrf(BlasIndex* rows, BlasIndex* cols, double* matrix, BlasIndex* lda, double* tau,
                  double* work, BlasIndex* lwork, BlasIndex* info) {
    ::dgeqrf_(rows, cols, matrix, lda, tau, work, lwork, info);
}

inline void ormqr(char* side, char* trans, BlasIndex* rows, BlasIndex* cols, BlasIndex* reflectors,
                  double* matrix, BlasIndex* lda, double* tau, double* output, BlasIndex* ldc,
                  double* work, BlasIndex* lwork, BlasIndex* info) {
    ::dormqr_(side, trans, rows, cols, reflectors, matrix, lda, tau, output, ldc, work, lwork, info);
}

inline void syevd(char* jobz, char* uplo, BlasIndex* order, double* matrix, BlasIndex* lda, double* eigenvalues,
                  double* work, BlasIndex* lwork, BlasIndex* iwork, BlasIndex* liwork, BlasIndex* info) {
    ::dsyevd_(jobz, uplo, order, matrix, lda, eigenvalues, work, lwork, iwork, liwork, info);
}
#pragma clang diagnostic pop

inline void gemv(const char* trans, const BlasIndex* rows, const BlasIndex* cols, const double* alpha,
                 const double* matrix, const BlasIndex* lda, const double* vec_in, const BlasIndex* incx,
                 const double* beta, double* vec_out, const BlasIndex* incy) {
    ::dgemv_(trans, rows, cols, alpha, matrix, lda, vec_in, incx, beta, vec_out, incy);
}

inline void gemm_call(const char* transa, const char* transb, const BlasIndex* rows, const BlasIndex* cols,
                      const BlasIndex* inner, const double* alpha, const double* lhs, const BlasIndex* lda,
                      const double* rhs, const BlasIndex* ldb, const double* beta, double* output,
                      const BlasIndex* ldc) {
    ::dgemm_(transa, transb, rows, cols, inner, alpha, lhs, lda, rhs, ldb, beta, output, ldc);
}

inline void syrk_call(const char* uplo, const char* trans, const BlasIndex* order, const BlasIndex* inner,
                      const double* alpha, const double* input, const BlasIndex* lda, const double* beta,
                      double* output, const BlasIndex* ldc) {
    ::dsyrk_(uplo, trans, order, inner, alpha, input, lda, beta, output, ldc);
}

} // namespace numeric_backend
