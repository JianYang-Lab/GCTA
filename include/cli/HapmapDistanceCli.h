#pragma once

#include "cli/NextOptions.h"

#include <string>

namespace cli {

struct HapmapDistanceCommand {
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    std::string map_prefix_;
};

struct HapmapDistanceParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    HapmapDistanceCommand command_;
    std::string help_text_;
    std::string error_message_;
};

HapmapDistanceParseResult parse_hapmap_distance_command(int argc, char* argv[]);

int run_next_hapmap_distance(int argc, char* argv[]);

} // namespace cli
