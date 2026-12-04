#pragma once

#include <string>
#include <vector>

namespace cli {

// Returns false with a user-facing error for malformed subcommands. On a
// recognized command, arguments holds argv[0] followed by the canonical flags.
bool translate_subcommand(int argc, char* const argv[],
                          std::vector<std::string>& arguments,
                          std::string& error);

} // namespace cli
