#pragma once

#include <string>
#include <string_view>
#include <vector>

namespace cli {

// Result of translating a Raw `--flag` invocation into a typed subcommand
// argv list. `argv_` starts with the original `argv[0]` followed by the typed
// command word, optional action word, positionals and translated options.
// Pure translation: never touches the logger, thread state, or filesystem.
struct RawTranslateResult {
    bool ok_ = false;
    std::vector<std::string> argv_;
    std::string error_message_;
};

// Returns true when `argv[1]` begins with `--` and is not handled directly by
// the typed top-level entry (`--help`, `--version`, `--config`, `--config=<file>`).
bool is_raw_flag_invocation(int argc, char* argv[]);

// Translates a Raw `--flag` invocation (`argc >= 2` and `argv[1]`
// starting with `--`) into the equivalent typed command line accepted by
// `cli::run_next`. On failure, `ok_` is false and `error_message_` explains why
// (suitable for exit code 2 before any log is opened).
RawTranslateResult translate_raw_argv(int argc, char* argv[]);

// Read-only, lexicographically sorted view of supported Raw flags for root
// help (excluding global no-ops, --save-ram and unsupported flags). Backing
// string literals and the returned vector have static storage duration.
const std::vector<std::string_view>& raw_flags();

} // namespace cli
