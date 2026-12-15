#include "infra/numeric_backend.h"

#include <omp.h>

#include <atomic>
#include <cmath>
#include <iostream>

namespace {

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

bool approx(double actual, double expected) {
    return std::fabs(actual - expected) < 1e-12;
}

bool check_blas_products() {
    // 2x2 column-major A = [[1, 3], [2, 4]], B = [[5, 7], [6, 8]].
    // A * B = [[23, 31], [34, 46]], A * A^T lower = [[10, *], [14, 20]].
    const double lhs[4] = {1.0, 2.0, 3.0, 4.0};
    const double rhs[4] = {5.0, 6.0, 7.0, 8.0};
    double product[4] = {0.0, 0.0, 0.0, 0.0};
    const char no_trans = 'N';
    const char trans = 'T';
    const char lower = 'L';
    const char upper = 'U';
    const int dim = 2;
    const double one = 1.0;
    const double zero = 0.0;
    const int inc = 1;

    numeric_backend::dgemm(&no_trans, &no_trans, &dim, &dim, &dim, &one, lhs, &dim, rhs, &dim, &zero, product, &dim);
    if (!approx(product[0], 23.0) || !approx(product[1], 34.0) || !approx(product[2], 31.0) ||
        !approx(product[3], 46.0)) {
        return false;
    }

    double sym[4] = {0.0, 0.0, 0.0, 0.0};
    numeric_backend::dsyrk(&lower, &no_trans, &dim, &dim, &one, lhs, &dim, &zero, sym, &dim);
    if (!approx(sym[0], 10.0) || !approx(sym[1], 14.0) || !approx(sym[3], 20.0)) return false;

    double sym_upper[4] = {0.0, 0.0, 0.0, 0.0};
    numeric_backend::syrk_call(&upper, &trans, &dim, &dim, &one, lhs, &dim, &zero, sym_upper, &dim);
    // A^T * A upper = [[5, 11], [*, 25]].
    if (!approx(sym_upper[0], 5.0) || !approx(sym_upper[2], 11.0) || !approx(sym_upper[3], 25.0)) return false;

    const double vec_in[2] = {1.0, 2.0};
    double vec_out[2] = {0.0, 0.0};
    numeric_backend::gemv(&no_trans, &dim, &dim, &one, lhs, &dim, vec_in, &inc, &zero, vec_out, &inc);
    if (!approx(vec_out[0], 7.0) || !approx(vec_out[1], 10.0)) return false;

    return true;
}

bool check_cast_double_to_float() {
    // count = 0 accepts empty arrays, including null pointers.
    numeric_backend::cast_double_to_float(nullptr, nullptr, 0);

    const double source[4] = {0.25, -1.5, 3.0, 0.5};
    float destination[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    numeric_backend::cast_double_to_float(source, destination, 4);
    for (int idx = 0; idx < 4; idx++) {
        if (!approx(destination[idx], source[idx])) return false;
    }
    return true;
}

} // namespace

int main() {
    numeric_backend::initialize();
    // A non-explicit call preserves MKL's own defaults while still allowing
    // backends that ignore OMP_NUM_THREADS (Accelerate) to pin the default.
    numeric_backend::set_num_threads(1, false);
    if (!check_blas_products()) return fail("BLAS products failed after non-explicit set_num_threads");

    numeric_backend::set_num_threads(1);
    if (!check_blas_products()) return fail("single-thread BLAS products failed");
    if (!check_cast_double_to_float()) return fail("double-to-float cast failed");

    numeric_backend::set_num_threads(4);
    if (!check_blas_products()) return fail("multi-thread BLAS products failed");

    {
        const numeric_backend::ScopedSingleThreadBlas guard;
        if (!check_blas_products()) return fail("scoped single-thread BLAS products failed");
    }

    if (!check_blas_products()) return fail("post-scope BLAS products failed");

    // Verify per-thread ScopedSingleThreadBlas inside an OpenMP parallel region
    // isolates each worker's BLAS threading state and restores it on exit.
    std::atomic<bool> omp_ok(true);
    #pragma omp parallel num_threads(4)
    {
        {
            const numeric_backend::ScopedSingleThreadBlas worker_guard;
            if (!check_blas_products()) {
                omp_ok.store(false);
            }
        }
    }
    if (!omp_ok.load()) return fail("OpenMP per-thread ScopedSingleThreadBlas check failed");

    return 0;
}
