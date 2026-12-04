#include "infra/memory_info.h"

#include <iostream>

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
#ifdef __linux__
    if (get_v_mem_kb() <= 0 || get_mem_kb() <= 0 || get_vm_peak_kb() <= 0 || get_mem_peak_kb() <= 0) {
        return fail("process memory counters failed");
    }
#endif

    return 0;
}
