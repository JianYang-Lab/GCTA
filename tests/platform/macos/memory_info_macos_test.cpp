#include "infra/memory_info.h"

#include <iostream>

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
    // macOS has no /proc/self/status: task_info(TASK_VM_INFO) reports current
    // virtual/resident sizes and getrusage reports peak resident size; only
    // peak virtual size has no kernel counter.
    if (get_v_mem_kb() <= 0 || get_mem_kb() <= 0 || get_vm_peak_kb() != -1 || get_mem_peak_kb() <= 0) {
        return fail("macOS memory counters failed");
    }
    return 0;
}
