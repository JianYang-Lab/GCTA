#include "cli/HapmapDistanceCli.h"

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

#include <string>

namespace cli {

HapmapDistanceParseResult parse_hapmap_distance_command(int argc, char* argv[]) {
    HapmapDistanceParseResult result;
    HapmapDistanceCommand& command = result.command_;

    CLI::App app{"Create genetic distances from HapMap genetic maps", "gcta64 hapmap-distance"};
    app.add_option("map-prefix", command.map_prefix_, "HapMap genetic map filename prefix")->required();
    app.add_option("--bfile", command.input_.bfile_, "PLINK binary fileset prefix")->required();
    add_out_option(app, command.runtime_);
    add_autosome_num_option(app, command.input_);
    add_threads_option(app, command.runtime_);

    if (!parse_app_with_help(app, argc, argv, {}, result.exit_code_, result.help_text_,
                             result.error_message_)) {
        return result;
    }

    result.should_run_ = true;
    return result;
}

} // namespace cli
