// Check the thread state numeric_backend drives in Accelerate:
// ScopedSingleThreadBlas selects single-threaded BLAS per OpenMP worker and
// restores it, and set_num_threads publishes the count through
// VECLIB_MAXIMUM_THREADS because Accelerate reads neither OMP_NUM_THREADS nor
// MKL_NUM_THREADS. CMake builds this test only with the Accelerate math
// backend.
#include "infra/numeric_backend.h"

#include <omp.h>

#include <atomic>
#include <cstdlib>
#include <iostream>
#include <string>

namespace {

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

} // namespace

int main() {
    numeric_backend::initialize();

    // Verify per-thread ScopedSingleThreadBlas inside an OpenMP parallel region
    // isolates each worker's BLAS threading state and restores it on exit.
    std::atomic<bool> omp_ok(true);
    #pragma omp parallel num_threads(4)
    {
        const enum BLAS_THREADING before = BLASGetThreading();
        {
            const numeric_backend::ScopedSingleThreadBlas worker_guard;
            if (BLASGetThreading() != BLAS_THREADING_SINGLE_THREADED) {
                omp_ok.store(false);
            }
        }
        if (BLASGetThreading() != before) {
            omp_ok.store(false);
        }
    }
    if (!omp_ok.load()) return fail("OpenMP per-thread ScopedSingleThreadBlas check failed");

    const char* original_veclib = std::getenv("VECLIB_MAXIMUM_THREADS");
    const bool had_veclib = original_veclib != nullptr;
    const std::string saved_veclib = had_veclib ? original_veclib : "";
    unsetenv("VECLIB_MAXIMUM_THREADS");
    numeric_backend::set_num_threads(2);
    const char* updated_veclib = std::getenv("VECLIB_MAXIMUM_THREADS");
    if (updated_veclib == nullptr || std::string(updated_veclib) != "2") {
        if (had_veclib) setenv("VECLIB_MAXIMUM_THREADS", saved_veclib.c_str(), 1);
        else unsetenv("VECLIB_MAXIMUM_THREADS");
        return fail("VECLIB_MAXIMUM_THREADS was not populated when unset");
    }
    if (had_veclib) setenv("VECLIB_MAXIMUM_THREADS", saved_veclib.c_str(), 1);
    else unsetenv("VECLIB_MAXIMUM_THREADS");

    return 0;
}
