#pragma once

// Portable Eigen-only fallback declarations for the standalone gcta::linalg
// subproject when a consumer selects GCTA_LINALG_MATH_BACKEND=eigen (for
// example Sanitizer/Coverage builds or platforms without MKL/Accelerate).

#include <Eigen/Cholesky>
#include <Eigen/Dense>

#include <cstddef>
#include <type_traits>

enum CBLAS_ORDER { CblasRowMajor = 101,
                   CblasColMajor = 102 };
enum CBLAS_TRANSPOSE { CblasNoTrans = 111,
                       CblasTrans = 112,
                       CblasConjTrans = 113 };
enum CBLAS_UPLO { CblasUpper = 121,
                  CblasLower = 122 };
enum CBLAS_SIDE { CblasLeft = 141,
                  CblasRight = 142 };

// Declare the two standard OpenMP C entry points used by ScopedSingleThreadBlas
// without including <omp.h>: consumers include numeric_backend.h without the
// package passing OpenMP include or compile options. The backend targets link
// the OpenMP runtime themselves.
extern "C" {
int omp_get_max_threads(void);
void omp_set_num_threads(int num_threads);
}

namespace numeric_backend {

using BlasIndex = int;
static_assert(std::is_same<BlasIndex, int>::value, "numeric_backend passes int indexes");

namespace detail {

template <typename Scalar>
void eigen_gemm(CBLAS_TRANSPOSE transa, CBLAS_TRANSPOSE transb, BlasIndex rows, BlasIndex cols, BlasIndex inner,
                Scalar alpha, const Scalar* lhs, BlasIndex lda, const Scalar* rhs, BlasIndex ldb, Scalar beta,
                Scalar* output, BlasIndex ldc) {
    using StridedConst = Eigen::Map<const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>, Eigen::Unaligned,
                                    Eigen::OuterStride<Eigen::Dynamic>>;
    using StridedMut = Eigen::Map<Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>, Eigen::Unaligned,
                                  Eigen::OuterStride<Eigen::Dynamic>>;
    const Eigen::Index lhs_rows = transa == CblasTrans ? inner : rows;
    const Eigen::Index lhs_cols = transa == CblasTrans ? rows : inner;
    const Eigen::Index rhs_rows = transb == CblasTrans ? cols : inner;
    const Eigen::Index rhs_cols = transb == CblasTrans ? inner : cols;
    StridedConst a(lhs, lhs_rows, lhs_cols, Eigen::OuterStride<Eigen::Dynamic>(lda));
    StridedConst b(rhs, rhs_rows, rhs_cols, Eigen::OuterStride<Eigen::Dynamic>(ldb));
    StridedMut c(output, rows, cols, Eigen::OuterStride<Eigen::Dynamic>(ldc));
    if (beta == Scalar(0)) {
        c.setZero();
    } else if (beta != Scalar(1)) {
        c *= beta;
    }
    if (transa == CblasTrans && transb == CblasTrans) {
        c.noalias() += alpha * (a.transpose() * b.transpose());
    } else if (transa == CblasTrans) {
        c.noalias() += alpha * (a.transpose() * b);
    } else if (transb == CblasTrans) {
        c.noalias() += alpha * (a * b.transpose());
    } else {
        c.noalias() += alpha * (a * b);
    }
}

template <typename Scalar>
void eigen_syrk(CBLAS_UPLO uplo, CBLAS_TRANSPOSE trans, BlasIndex order, BlasIndex inner, Scalar alpha,
                const Scalar* input, BlasIndex lda, Scalar beta, Scalar* output, BlasIndex ldc) {
    using StridedConst = Eigen::Map<const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>, Eigen::Unaligned,
                                    Eigen::OuterStride<Eigen::Dynamic>>;
    using StridedMut = Eigen::Map<Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>, Eigen::Unaligned,
                                  Eigen::OuterStride<Eigen::Dynamic>>;
    const Eigen::Index in_rows = trans == CblasTrans ? inner : order;
    const Eigen::Index in_cols = trans == CblasTrans ? order : inner;
    StridedConst a(input, in_rows, in_cols, Eigen::OuterStride<Eigen::Dynamic>(lda));
    StridedMut c(output, order, order, Eigen::OuterStride<Eigen::Dynamic>(ldc));
    if (uplo == CblasLower) {
        if (beta == Scalar(0)) {
            c.template triangularView<Eigen::Lower>().setZero();
        } else if (beta != Scalar(1)) {
            c.template triangularView<Eigen::Lower>() *= beta;
        }
        if (trans == CblasTrans) {
            c.template selfadjointView<Eigen::Lower>().rankUpdate(a.transpose(), alpha);
        } else {
            c.template selfadjointView<Eigen::Lower>().rankUpdate(a, alpha);
        }
    } else {
        if (beta == Scalar(0)) {
            c.template triangularView<Eigen::Upper>().setZero();
        } else if (beta != Scalar(1)) {
            c.template triangularView<Eigen::Upper>() *= beta;
        }
        if (trans == CblasTrans) {
            c.template selfadjointView<Eigen::Upper>().rankUpdate(a.transpose(), alpha);
        } else {
            c.template selfadjointView<Eigen::Upper>().rankUpdate(a, alpha);
        }
    }
}

inline CBLAS_TRANSPOSE char_to_trans(char trans) {
    return (trans == 'T' || trans == 't' || trans == 'C' || trans == 'c') ? CblasTrans : CblasNoTrans;
}

inline CBLAS_UPLO char_to_uplo(char uplo) {
    return (uplo == 'U' || uplo == 'u') ? CblasUpper : CblasLower;
}

} // namespace detail

inline void potrf(char* uplo, BlasIndex* order, double* matrix, BlasIndex* lda, BlasIndex* info) {
    Eigen::Map<Eigen::MatrixXd, Eigen::Unaligned, Eigen::OuterStride<Eigen::Dynamic>> mat(
        matrix, *order, *order, Eigen::OuterStride<Eigen::Dynamic>(*lda));
    if (*uplo == 'U' || *uplo == 'u') {
        Eigen::LLT<Eigen::MatrixXd, Eigen::Upper> llt(mat);
        if (llt.info() != Eigen::Success) {
            *info = 1;
            return;
        }
        mat.triangularView<Eigen::Upper>() = llt.matrixU();
    } else {
        Eigen::LLT<Eigen::MatrixXd, Eigen::Lower> llt(mat);
        if (llt.info() != Eigen::Success) {
            *info = 1;
            return;
        }
        mat.triangularView<Eigen::Lower>() = llt.matrixL();
    }
    *info = 0;
}

inline void potri(char* uplo, BlasIndex* order, double* matrix, BlasIndex* lda, BlasIndex* info) {
    Eigen::Map<Eigen::MatrixXd, Eigen::Unaligned, Eigen::OuterStride<Eigen::Dynamic>> mat(
        matrix, *order, *order, Eigen::OuterStride<Eigen::Dynamic>(*lda));
    const Eigen::MatrixXd identity = Eigen::MatrixXd::Identity(*order, *order);
    if (*uplo == 'U' || *uplo == 'u') {
        const Eigen::MatrixXd inv_u = mat.triangularView<Eigen::Upper>().solve(identity);
        mat.triangularView<Eigen::Upper>() = inv_u * inv_u.transpose();
    } else {
        const Eigen::MatrixXd inv_l = mat.triangularView<Eigen::Lower>().solve(identity);
        mat.triangularView<Eigen::Lower>() = inv_l.transpose() * inv_l;
    }
    *info = 0;
}

inline void gemm_call(const char* transa, const char* transb, const BlasIndex* rows, const BlasIndex* cols,
                      const BlasIndex* inner, const double* alpha, const double* lhs, const BlasIndex* lda,
                      const double* rhs, const BlasIndex* ldb, const double* beta, double* output,
                      const BlasIndex* ldc) {
    detail::eigen_gemm<double>(detail::char_to_trans(*transa), detail::char_to_trans(*transb), *rows, *cols, *inner,
                               *alpha, lhs, *lda, rhs, *ldb, *beta, output, *ldc);
}

inline void syrk_call(const char* uplo, const char* trans, const BlasIndex* order, const BlasIndex* inner,
                      const double* alpha, const double* input, const BlasIndex* lda, const double* beta,
                      double* output, const BlasIndex* ldc) {
    detail::eigen_syrk<double>(detail::char_to_uplo(*uplo), detail::char_to_trans(*trans), *order, *inner, *alpha,
                               input, *lda, *beta, output, *ldc);
}

inline void cast_double_to_float(const double* src, float* dst, std::size_t count) {
    for (std::size_t idx = 0; idx < count; ++idx) {
        dst[idx] = static_cast<float>(src[idx]);
    }
}

// Pin the calling task's OpenMP thread limit to one while an outer OpenMP
// region owns concurrency, and restore the previous OpenMP limit on exit.
// omp_set_num_threads writes the task ICV that Eigen's default nbThreads()
// reads through omp_get_max_threads(), unlike Eigen::setNbThreads which writes
// one process-wide non-atomic static shared by every thread. When no such
// Eigen::setNbThreads(n>0) override is active, nbThreads() therefore reads 1
// inside the guard and parallelize_gemm stays serial. If a caller did set
// Eigen::setNbThreads(n>0), Eigen::nbThreads() still reports n inside this
// guard; the guard deliberately does not write that process-wide static
// (doing so races with other threads), and callers that must keep internal
// Eigen GEMMs serial regardless of that override use an explicit serial
// product path (see HostFoldedEigen.cpp).
class ScopedSingleThreadBlas {
  public:
    ScopedSingleThreadBlas() : previous_threads_(::omp_get_max_threads()) {
        ::omp_set_num_threads(1);
    }
    ~ScopedSingleThreadBlas() {
        ::omp_set_num_threads(previous_threads_);
    }

    ScopedSingleThreadBlas(const ScopedSingleThreadBlas&) = delete;
    ScopedSingleThreadBlas& operator=(const ScopedSingleThreadBlas&) = delete;

  private:
    int previous_threads_;
};

} // namespace numeric_backend

inline void cblas_sgemm(CBLAS_ORDER, CBLAS_TRANSPOSE transa, CBLAS_TRANSPOSE transb, int rows, int cols, int inner,
                        float alpha, const float* lhs, int lda, const float* rhs, int ldb, float beta, float* output,
                        int ldc) {
    numeric_backend::detail::eigen_gemm<float>(transa, transb, rows, cols, inner, alpha, lhs, lda, rhs, ldb, beta,
                                               output, ldc);
}

inline void cblas_dgemm(CBLAS_ORDER, CBLAS_TRANSPOSE transa, CBLAS_TRANSPOSE transb, int rows, int cols, int inner,
                        double alpha, const double* lhs, int lda, const double* rhs, int ldb, double beta,
                        double* output, int ldc) {
    numeric_backend::detail::eigen_gemm<double>(transa, transb, rows, cols, inner, alpha, lhs, lda, rhs, ldb, beta,
                                                output, ldc);
}

inline void cblas_ssyrk(CBLAS_ORDER, CBLAS_UPLO uplo, CBLAS_TRANSPOSE trans, int order, int inner, float alpha,
                        const float* input, int lda, float beta, float* output, int ldc) {
    numeric_backend::detail::eigen_syrk<float>(uplo, trans, order, inner, alpha, input, lda, beta, output, ldc);
}

inline void cblas_dsyrk(CBLAS_ORDER, CBLAS_UPLO uplo, CBLAS_TRANSPOSE trans, int order, int inner, double alpha,
                        const double* input, int lda, double beta, double* output, int ldc) {
    numeric_backend::detail::eigen_syrk<double>(uplo, trans, order, inner, alpha, input, lda, beta, output, ldc);
}
