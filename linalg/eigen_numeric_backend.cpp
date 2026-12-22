#include "infra/numeric_backend.h"

#include <string>

namespace numeric_backend {

namespace {

void eigen_dsyrk_entry(const char* uplo, const char* trans, const int* order, const int* inner, const double* alpha,
                       const double* input, const int* lda, const double* beta, double* output, const int* ldc) {
    syrk_call(uplo, trans, order, inner, alpha, input, lda, beta, output, ldc);
}

void eigen_dgemm_entry(const char* transa, const char* transb, const int* rows, const int* cols, const int* inner,
                       const double* alpha, const double* lhs, const int* lda, const double* rhs, const int* ldb,
                       const double* beta, double* output, const int* ldc) {
    gemm_call(transa, transb, rows, cols, inner, alpha, lhs, lda, rhs, ldb, beta, output, ldc);
}

} // namespace

DsyrkFunc dsyrk = &eigen_dsyrk_entry;
DgemmFunc dgemm = &eigen_dgemm_entry;
std::string current_name = "EIGEN";

void set_num_threads(int, bool) {
}

} // namespace numeric_backend
