// Check the thread state numeric_backend drives in MKL: set_num_threads sets
// the global MKL thread count and disables dynamic sizing only on an explicit
// request, and ScopedSingleThreadBlas pins the calling thread through
// MKL_Set_Num_Threads_Local. CMake builds this test only with the MKL math
// backend; tests/backend/accelerate/ holds the Accelerate counterpart.
#include "infra/numeric_backend.h"

#include <iostream>

namespace {

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

} // namespace

int main() {
    numeric_backend::initialize();
    const int max_threads_before = MKL_Get_Max_Threads();
    const int dynamic_before = MKL_Get_Dynamic();
    // A non-explicit call preserves MKL's own defaults while still allowing
    // backends that ignore OMP_NUM_THREADS (Accelerate) to pin the default.
    numeric_backend::set_num_threads(1, false);
    if (MKL_Get_Max_Threads() != max_threads_before || MKL_Get_Dynamic() != dynamic_before) {
        return fail("non-explicit set_num_threads changed the MKL configuration");
    }

    numeric_backend::set_num_threads(1);
    if (MKL_Get_Max_Threads() != 1 || MKL_Get_Dynamic() != 0) {
        return fail("MKL single-thread configuration did not take effect");
    }

    numeric_backend::set_num_threads(4);
    if (MKL_Get_Max_Threads() != 4 || MKL_Get_Dynamic() != 0) {
        return fail("MKL multi-thread configuration did not take effect");
    }

    {
        const numeric_backend::ScopedSingleThreadBlas guard;
        if (MKL_Set_Num_Threads_Local(1) != 1) {
            return fail("ScopedSingleThreadBlas did not pin MKL local threads to 1");
        }
    }

    if (MKL_Set_Num_Threads_Local(0) != 0) {
        return fail("ScopedSingleThreadBlas did not restore previous MKL local thread state");
    }

    std::cout << "numeric_backend_mkl_test: all checks passed\n";
    return 0;
}
