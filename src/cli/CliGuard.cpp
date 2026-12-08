#include "cli/CliGuard.h"

#include "infra/Logger.h"

#include <exception>

namespace cli {

int run_guarded(const std::function<int()>& action) {
    int exit_code = 0;
    try {
        exit_code = action();
    } catch (const std::exception& error) {
        LOGGER.e(0, error.what());
    } catch (...) {
        LOGGER.e(0, "unhandled unknown error.");
    }
    return exit_code;
}

} // namespace cli
