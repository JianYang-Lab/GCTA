#include "infra/system_info.h"

#include <cstdlib>
#include <iostream>
#include <string>

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
    if (get_os_name().empty() || get_local_time().empty()) return fail("system helpers failed");
    const std::string simd_label = get_ss_evar();
    if (simd_label != "avx512" && simd_label != "avx2" && simd_label != "avx" && simd_label != "sse4" &&
        simd_label != "sse2" && simd_label != "neon" && simd_label != "unknown") {
        return fail("get_ss_evar returned an unexpected label");
    }
    const std::string cpu_name = get_cpu_name();
    if (cpu_name.empty() || cpu_name.find('\n') != std::string::npos || cpu_name.find('\r') != std::string::npos) {
        return fail("CPU name was empty or contained a newline");
    }

    // HOSTNAME wins when it is set and gethostname answers otherwise. The
    // original value is restored, so the environment of the process is the
    // same after the test as before.
    const char* original_value = getenv("HOSTNAME");
    const bool was_set = original_value != nullptr;
    const std::string original_name = was_set ? original_value : "";
    setenv("HOSTNAME", "gcta-test-host", 1);
    if (get_host_name() != "gcta-test-host") return fail("HOSTNAME was not used");
    unsetenv("HOSTNAME");
    if (get_host_name().empty()) return fail("hostname fallback failed");
    if (was_set) setenv("HOSTNAME", original_name.c_str(), 1);
    else unsetenv("HOSTNAME");

    return 0;
}
