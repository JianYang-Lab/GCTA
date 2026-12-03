#include "infra/memory_info.h"

#include <iostream>

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
#ifdef __linux__
    if (getVMemKB() <= 0 || getMemKB() <= 0 || getVMPeakKB() <= 0 || getMemPeakKB() <= 0) {
        return fail("process memory counters failed");
    }
#endif

    return 0;
}
