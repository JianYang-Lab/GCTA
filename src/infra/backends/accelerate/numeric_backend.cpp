#include "infra/environment.h"
#include "infra/numeric_backend.h"

#include "backends/openblas/runtime_override.h"

#include <cstdlib>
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

void set_num_threads(int num_threads, bool) {
    // Accelerate ignores OMP_NUM_THREADS. On macOS 15+, BLASSetThreading pins
    // single-thread invocations immediately; exporting VECLIB_MAXIMUM_THREADS
    // when unset also bounds Accelerate's multi-threaded pool before its first
    // BLAS call. Both explicit and default runs therefore pin Accelerate.
    if (num_threads > 0 && std::getenv("VECLIB_MAXIMUM_THREADS") == nullptr) {
        infra::set_environment("VECLIB_MAXIMUM_THREADS", std::to_string(num_threads));
    }
    BLASSetThreading(num_threads <= 1 ? BLAS_THREADING_SINGLE_THREADED : BLAS_THREADING_MULTI_THREADED);
    detail::set_override_num_threads(num_threads > 0 ? num_threads : 1);
}

} // namespace numeric_backend
