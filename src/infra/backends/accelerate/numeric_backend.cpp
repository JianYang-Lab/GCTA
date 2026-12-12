#include "infra/numeric_backend.h"

#include <string>

namespace numeric_backend {
namespace {

// Route the Fortran-style function pointers used by PartitionedGrmCpu through
// Accelerate's $NEWLAPACK CBLAS entry points without function-pointer casts.
void accelerate_dsyrk(const char* uplo, const char* trans, const int* order, const int* inner, const double* alpha,
                      const double* input, const int* lda, const double* beta, double* output, const int* ldc) {
    syrk_call(uplo, trans, order, inner, alpha, input, lda, beta, output, ldc);
}

void accelerate_dgemm(const char* transa, const char* transb, const int* rows, const int* cols, const int* inner,
                      const double* alpha, const double* lhs, const int* lda, const double* rhs, const int* ldb,
                      const double* beta, double* output, const int* ldc) {
    gemm_call(transa, transb, rows, cols, inner, alpha, lhs, lda, rhs, ldb, beta, output, ldc);
}

} // namespace

DsyrkFunc dsyrk = &accelerate_dsyrk;
DgemmFunc dgemm = &accelerate_dgemm;
std::string current_name = "SYSTEM";

} // namespace numeric_backend
