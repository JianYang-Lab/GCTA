// Process boundary of the typed entry: every exception escaping a command
// must be reported through the legacy error path and end the process with the
// failure exit code instead of terminating it through an uncaught throw.

#include "cli/CliGuard.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>

#ifndef _WIN32
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

#ifndef _WIN32
bool expect_fatal(const std::function<void()>& action, const std::string& diagnostic) {
    static int case_index = 0;
    const auto path = std::filesystem::temp_directory_path() /
                      ("gcta_cli_guard_" + std::to_string(getpid()) + "_" + std::to_string(case_index++) + ".log");
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork guard test");
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout) || !freopen(path.c_str(), "w", stderr)) _exit(2);
        action();
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) return check(false, "could not wait for guard test");
    std::ifstream stream(path);
    const std::string contents((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
    std::filesystem::remove(path);
    return check(WIFEXITED(status) && WEXITSTATUS(status) == EXIT_FAILURE,
                 "guarded exception did not exit with the failure code") &&
           check(contents.find(diagnostic) != std::string::npos, "guard diagnostic differs: " + contents);
}
#endif

} // namespace

int main() {
    if (!check(cli::run_guarded([] { return 7; }) == 7, "guarded action result differs")) return 1;
#ifndef _WIN32
    if (!expect_fatal([] { cli::run_guarded([]() -> int { throw std::runtime_error("guard probe"); }); },
                      "guard probe")) {
        return 1;
    }
    if (!expect_fatal([] { cli::run_guarded([]() -> int { throw 7; }); }, "unhandled unknown error.")) return 1;
#endif
    return 0;
}
