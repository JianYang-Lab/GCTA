#pragma once

// The private declarations of the MKL backend, reached through the generated
// infra/backend_selection.h. MKL is used through its LP64 interface, where
// every index is an int.

#include <mkl.h>

#include <cstddef>
#include <type_traits>

namespace numeric_backend {

// MKL's LP64 interface indexes with MKL_INT.
using BlasIndex = MKL_INT;
static_assert(std::is_same<BlasIndex, int>::value, "the numeric_backend interface passes int indexes, which is MKL's LP64 interface");

// LAPACK and Fortran-style BLAS routines under their backend-neutral names.
inline void potrf(char* uplo, BlasIndex* order, double* matrix, BlasIndex* lda, BlasIndex* info) {
    ::dpotrf(uplo, order, matrix, lda, info);
}

inline void potri(char* uplo, BlasIndex* order, double* matrix, BlasIndex* lda, BlasIndex* info) {
    ::dpotri(uplo, order, matrix, lda, info);
}

inline void getrf(BlasIndex* rows, BlasIndex* cols, double* matrix, BlasIndex* lda, BlasIndex* ipiv,
                  BlasIndex* info) {
    ::dgetrf(rows, cols, matrix, lda, ipiv, info);
}

inline void getri(BlasIndex* order, double* matrix, BlasIndex* lda, BlasIndex* ipiv, double* work,
                  BlasIndex* lwork, BlasIndex* info) {
    ::dgetri(order, matrix, lda, ipiv, work, lwork, info);
}

inline void geqrf(BlasIndex* rows, BlasIndex* cols, double* matrix, BlasIndex* lda, double* tau,
                  double* work, BlasIndex* lwork, BlasIndex* info) {
    ::dgeqrf(rows, cols, matrix, lda, tau, work, lwork, info);
}

inline void ormqr(char* side, char* trans, BlasIndex* rows, BlasIndex* cols, BlasIndex* reflectors,
                  double* matrix, BlasIndex* lda, double* tau, double* output, BlasIndex* ldc,
                  double* work, BlasIndex* lwork, BlasIndex* info) {
    ::dormqr(side, trans, rows, cols, reflectors, matrix, lda, tau, output, ldc, work, lwork, info);
}

inline void gemv(const char* trans, const BlasIndex* rows, const BlasIndex* cols, const double* alpha,
                 const double* matrix, const BlasIndex* lda, const double* vec_in, const BlasIndex* incx,
                 const double* beta, double* vec_out, const BlasIndex* incy) {
    ::dgemv(trans, rows, cols, alpha, matrix, lda, vec_in, incx, beta, vec_out, incy);
}

inline void gemm_call(const char* transa, const char* transb, const BlasIndex* rows, const BlasIndex* cols,
                      const BlasIndex* inner, const double* alpha, const double* lhs, const BlasIndex* lda,
                      const double* rhs, const BlasIndex* ldb, const double* beta, double* output,
                      const BlasIndex* ldc) {
    ::dgemm(transa, transb, rows, cols, inner, alpha, lhs, lda, rhs, ldb, beta, output, ldc);
}

inline void syrk_call(const char* uplo, const char* trans, const BlasIndex* order, const BlasIndex* inner,
                      const double* alpha, const double* input, const BlasIndex* lda, const double* beta,
                      double* output, const BlasIndex* ldc) {
    ::dsyrk(uplo, trans, order, inner, alpha, input, lda, beta, output, ldc);
}

inline void cast_double_to_float(const double* src, float* dst, std::size_t count) {
    for (std::size_t idx = 0; idx < count; ++idx) {
        dst[idx] = static_cast<float>(src[idx]);
    }
}

// Pin the calling thread's MKL work to one thread while an enclosing OpenMP
// parallel region already owns concurrency, and restore the previous
// thread-local limit (0 = process default) on scope exit.
class ScopedSingleThreadBlas {
  public:
    ScopedSingleThreadBlas() : previous_threads_(::MKL_Set_Num_Threads_Local(1)) {
    }
    ~ScopedSingleThreadBlas() {
        ::MKL_Set_Num_Threads_Local(previous_threads_);
    }

    ScopedSingleThreadBlas(const ScopedSingleThreadBlas&) = delete;
    ScopedSingleThreadBlas& operator=(const ScopedSingleThreadBlas&) = delete;

  private:
    int previous_threads_;
};

} // namespace numeric_backend
