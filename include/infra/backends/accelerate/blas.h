#pragma once

// The private declarations of the Accelerate backend, reached through the
// generated infra/backend_selection.h. Accelerate is used through its LP64
// $NEWLAPACK interface (ACCELERATE_NEW_LAPACK without ACCELERATE_LAPACK_ILP64),
// where every index is an int.

#include <cblas_new.h>
#include <lapack.h>
#include <thread_api.h>
#include <vDSP.h>

#include <cstddef>
#include <type_traits>

namespace numeric_backend {

// Accelerate's LP64 $NEWLAPACK interface indexes with int.
using BlasIndex = __LAPACK_int;
static_assert(std::is_same<BlasIndex, int>::value,
              "the numeric_backend interface passes int indexes, which is Accelerate's LP64 interface");

namespace detail {

inline CBLAS_TRANSPOSE to_cblas_transpose(char trans) {
    return (trans == 'T' || trans == 't' || trans == 'C' || trans == 'c') ? CblasTrans : CblasNoTrans;
}

inline CBLAS_UPLO to_cblas_uplo(char uplo) {
    return (uplo == 'U' || uplo == 'u') ? CblasUpper : CblasLower;
}

} // namespace detail

// LAPACK and Fortran-style BLAS routines under their backend-neutral names.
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

inline void syevd_2stage(char* jobz, char* uplo, BlasIndex* order, double* matrix, BlasIndex* lda, double* eigenvalues,
                         double* work, BlasIndex* lwork, BlasIndex* iwork, BlasIndex* liwork, BlasIndex* info) {
    ::dsyevd_2stage_(jobz, uplo, order, matrix, lda, eigenvalues, work, lwork, iwork, liwork, info);
}

inline void syevd_float(char* jobz, char* uplo, BlasIndex* order, float* matrix, BlasIndex* lda, float* eigenvalues,
                        float* work, BlasIndex* lwork, BlasIndex* iwork, BlasIndex* liwork, BlasIndex* info) {
    ::ssyevd_(jobz, uplo, order, matrix, lda, eigenvalues, work, lwork, iwork, liwork, info);
}

inline void syevd_2stage_float(char* jobz, char* uplo, BlasIndex* order, float* matrix, BlasIndex* lda,
                               float* eigenvalues, float* work, BlasIndex* lwork, BlasIndex* iwork, BlasIndex* liwork,
                               BlasIndex* info) {
    ::ssyevd_2stage_(jobz, uplo, order, matrix, lda, eigenvalues, work, lwork, iwork, liwork, info);
}

inline void gemv(const char* trans, const BlasIndex* rows, const BlasIndex* cols, const double* alpha,
                 const double* matrix, const BlasIndex* lda, const double* vec_in, const BlasIndex* incx,
                 const double* beta, double* vec_out, const BlasIndex* incy) {
    cblas_dgemv(CblasColMajor, detail::to_cblas_transpose(*trans), *rows, *cols, *alpha, matrix, *lda, vec_in, *incx,
                *beta, vec_out, *incy);
}

inline void gemm_call(const char* transa, const char* transb, const BlasIndex* rows, const BlasIndex* cols,
                      const BlasIndex* inner, const double* alpha, const double* lhs, const BlasIndex* lda,
                      const double* rhs, const BlasIndex* ldb, const double* beta, double* output,
                      const BlasIndex* ldc) {
    cblas_dgemm(CblasColMajor, detail::to_cblas_transpose(*transa), detail::to_cblas_transpose(*transb), *rows, *cols,
                *inner, *alpha, lhs, *lda, rhs, *ldb, *beta, output, *ldc);
}

inline void syrk_call(const char* uplo, const char* trans, const BlasIndex* order, const BlasIndex* inner,
                      const double* alpha, const double* input, const BlasIndex* lda, const double* beta,
                      double* output, const BlasIndex* ldc) {
    cblas_dsyrk(CblasColMajor, detail::to_cblas_uplo(*uplo), detail::to_cblas_transpose(*trans), *order, *inner, *alpha,
                input, *lda, *beta, output, *ldc);
}

// vDSP's conversion is vectorised and reads no element when count is zero, so
// the empty case skips the call rather than relying on a null source pointer.
inline void cast_double_to_float(const double* src, float* dst, std::size_t count) {
    if (count == 0) return;
    vDSP_vdpsp(src, 1, dst, 1, static_cast<vDSP_Length>(count));
}

// Per-thread guard that pins Accelerate to single-threaded BLAS/LAPACK while an
// outer OpenMP region already distributes work across cores, preventing nested
// OpenMP x GCD oversubscription and AMX contention on Apple Silicon.
class ScopedSingleThreadBlas {
  public:
    ScopedSingleThreadBlas() : previous_(BLASGetThreading()) {
        BLASSetThreading(BLAS_THREADING_SINGLE_THREADED);
    }

    ~ScopedSingleThreadBlas() {
        BLASSetThreading(previous_);
    }

    ScopedSingleThreadBlas(const ScopedSingleThreadBlas&) = delete;
    ScopedSingleThreadBlas& operator=(const ScopedSingleThreadBlas&) = delete;

  private:
    enum BLAS_THREADING previous_;
};

} // namespace numeric_backend
