#pragma once

#include <string>
#include <vector>

namespace cli {

// Static part of the version banner: name, version, build and copyright,
// printed to the terminal for every invocation but --version, before any
// dispatch, so help and usage errors carry it too. The `Analysis started`
// and `Hostname` lines wait for the run (cli::RuntimeScope).
void print_version_banner();

// Grouped top-level command list of the typed entry, printed by
// `gcta64 --help`/`-h` after the version banner and before any log file is
// opened.
void print_root_help();

// Script-friendly version line, printed by `gcta64 --version`/`-V` without
// the version banner and before any log file is opened.
void print_version();

// Hint appended to the unknown-command diagnostic: the first retired raw-flag
// spelling found in argv[1:], else the nearest valid top-level command of a
// non-flag command word. Returns an empty string when neither applies.
std::string unknown_command_hint(const std::string& command, int argc, char* argv[]);

// Entry point of the typed command families. argv[1] names the family; the
// family router reads its action and options from argv[2:]. Help and usage
// errors return before the log file is created; runtime failures keep the
// legacy diagnostics and exit code 1.
int run_next(int argc, char* argv[]);

} // namespace cli
