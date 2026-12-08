#pragma once

#include <functional>

namespace cli {

// Runs one top-level action behind the process exception boundary: an
// exception escaping the command tree is reported through the legacy error
// path (LOGGER.e exits with EXIT_FAILURE) instead of terminating the process.
int run_guarded(const std::function<int()>& action);

} // namespace cli
