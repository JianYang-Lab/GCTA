// Consumer compile/link regression for the installed Eigen gcta_linalg
// package: include <omp.h> before infra/numeric_backend.h in a translation
// unit compiled WITHOUT OpenMP compile options (_OPENMP stays undefined).
// The target links only gcta::linalg, which links the OpenMP runtime for the
// archives through link-only edges, and takes only <omp.h>'s include directory
// from OpenMP_CXX_INCLUDE_DIRS. Built by tests/linalg_package_consumer and
// run by tests/linalg_package_smoke.cmake.
#include <omp.h>

#include "infra/numeric_backend.h"

#include <cstdlib>
#include <iostream>

namespace {

#define GCTA_TEST_STRINGIFY_IMPL(value) #value
#define GCTA_TEST_STRINGIFY(value) GCTA_TEST_STRINGIFY_IMPL(value)
constexpr char openmp_macro_text[] = GCTA_TEST_STRINGIFY(_OPENMP);
#undef GCTA_TEST_STRINGIFY
#undef GCTA_TEST_STRINGIFY_IMPL

// OpenMP defines _OPENMP as an integer year/month literal (yyyymm), never a
// token starting with an underscore; stringification checks that without an
// #ifdef, which style.audit forbids under tests/.
static_assert(openmp_macro_text[0] == '_', "consumer translation unit must be compiled without OpenMP compile options");

} // namespace

int main() {
    omp_set_dynamic(0);
    omp_set_num_threads(4);
    if (omp_get_max_threads() != 4) {
        std::cerr << "failed to set four OpenMP threads without -fopenmp\n";
        return EXIT_FAILURE;
    }
    {
        const numeric_backend::ScopedSingleThreadBlas guard;
        if (omp_get_max_threads() != 1) {
            std::cerr << "ScopedSingleThreadBlas did not pin OpenMP max threads to one\n";
            return EXIT_FAILURE;
        }
        {
            const numeric_backend::ScopedSingleThreadBlas nested_guard;
            if (omp_get_max_threads() != 1) {
                std::cerr << "nested ScopedSingleThreadBlas changed pinned OpenMP max threads\n";
                return EXIT_FAILURE;
            }
        }
        if (omp_get_max_threads() != 1) {
            std::cerr << "nested ScopedSingleThreadBlas changed outer guard thread limit\n";
            return EXIT_FAILURE;
        }
    }
    if (omp_get_max_threads() != 4) {
        std::cerr << "ScopedSingleThreadBlas did not restore OpenMP max threads\n";
        return EXIT_FAILURE;
    }
    std::cout << "omp_header_before_backend_test: passed with _OPENMP undefined\n";
    return EXIT_SUCCESS;
}
