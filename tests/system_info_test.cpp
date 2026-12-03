#include "infra/system_info.h"

#include <cstdlib>
#include <iostream>
#include <string>

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
    if (getOSName().empty() || getSSEvar().empty() || getLocalTime().empty()) return fail("system helpers failed");

#ifndef _WIN32
    unsetenv("HOSTNAME");
    if (getHostName().empty()) return fail("hostname fallback failed");
#endif

    return 0;
}
