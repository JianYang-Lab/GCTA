#include "infra/system_info.h"

#include <cstdlib>
#include <iostream>
#include <string>

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
    if (get_os_name().empty() || get_ss_evar().empty() || get_local_time().empty()) return fail("system helpers failed");

#ifndef _WIN32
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
#endif

    return 0;
}
