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
    unsetenv("HOSTNAME");
    if (get_host_name().empty()) return fail("hostname fallback failed");
#endif

    return 0;
}
