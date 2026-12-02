#ifndef CLI_SUBCOMMAND_H
#define CLI_SUBCOMMAND_H

#include <string>
#include <vector>

namespace cli {

// Returns false with a user-facing error for malformed subcommands. On a
// recognized command, arguments holds argv[0] followed by the canonical flags.
bool translateSubcommand(int argc, char* const argv[],
                         std::vector<std::string>& arguments,
                         std::string& error);

} // namespace cli

#endif
