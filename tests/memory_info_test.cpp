#include "infra/memory_info.h"

#include <iostream>

int parse_line(char* line);

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
    char valid_line[] = "VmRSS: 1234 kB\n";
    char invalid_line[] = "VmRSS: unavailable\n";
    char overflow_line[] = "VmRSS: 999999999999999999999999 kB\n";
    if (parse_line(valid_line) != 1234) return fail("valid memory line parsing failed");
    if (parse_line(invalid_line) != -1 || parse_line(nullptr) != -1) return fail("invalid memory line was accepted");
    if (parse_line(overflow_line) != -1) return fail("overflowing memory line was accepted");

#ifdef __linux__
    if (get_v_mem_kb() <= 0 || get_mem_kb() <= 0 || get_vm_peak_kb() <= 0 || get_mem_peak_kb() <= 0) {
        return fail("process memory counters failed");
    }
#elif defined(__APPLE__)
    // macOS has no /proc/self/status: task_info(TASK_VM_INFO) reports current
    // virtual/resident sizes and getrusage reports peak resident size; only
    // peak virtual size has no kernel counter.
    if (get_v_mem_kb() <= 0 || get_mem_kb() <= 0 || get_vm_peak_kb() != -1 || get_mem_peak_kb() <= 0) {
        return fail("macOS memory counters failed");
    }
#endif

    return 0;
}
