#pragma once

namespace cli {

// Concise top-level command list of the typed entry, printed by
// `gcta64 --help`/`-h` before any log file is opened.
void print_root_help();

// Entry point of the typed command families. argv[1] names the family; the
// family router reads its action and options from argv[2:]. Help and usage
// errors return before the log file is created; runtime failures keep the
// legacy diagnostics and exit code 1.
int run_next(int argc, char* argv[]);

} // namespace cli
