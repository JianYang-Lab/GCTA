// Parser for the migration-period `next grm build` command. It builds a typed
// cli::GrmCommand with CLI11 and never serializes canonical legacy argv; the
// legacy raw-flag path of gcta64 stays byte-identical and untouched.

#include "cli/GrmCli.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <string>
#include <vector>

namespace cli {
namespace {

// The legacy --rm-high-ld window is (0, 1) exclusive; the default stays the
// unset -1 marker that the runner feeds to the GenotypeData constructor.
std::string rm_high_ld_error(double rm_high_ld) {
    if (std::isfinite(rm_high_ld) && rm_high_ld > 0.0 && rm_high_ld < 1.0) return "";
    return "--rm-high-ld must be a finite value in (0, 1)";
}

} // namespace

GrmParseResult parse_grm_command(int argc, char* argv[]) {
    GrmParseResult result;
    GrmCommand& command = result.command_;

    CLI::App app{"GRM construction from PLINK binary filesets", "gcta64 next grm"};
    app.require_subcommand(1);

    auto* build = app.add_subcommand("build", "Build a genetic relationship matrix (GRM)");
    add_out_option(*build, command.runtime_);
    add_genotype_input_options(*build, command.input_);
    add_update_sex_option(*build, command.input_);
    add_threads_option(*build, command.runtime_);
    build->add_option("--algorithm", command.algorithm_,
                      "Standardization algorithm: 0 VanRaden, 1 Yang et al.")
        ->check(CLI::IsMember({0, 1}));
    build->add_flag("--dominance", command.dominance_, "Build the dominance relationship matrix");
    build->add_flag("--xchr", command.xchr_, "Build the X-chromosome GRM");
    build->add_flag("--inbred", command.inbred_, "Halve the diagonal for fully inbred samples");
    build->add_option("--subpopulation-file", command.subpopulation_file_,
                      "File of FID, IID and subpopulation label rows to standardize within")
        ->check(CLI::ExistingFile);
    build->add_flag("--f3-diagonal", command.diagonal_f3_, "Use the F^3 estimator on the diagonal");
    std::string output_format = "binary";
    build->add_option("--output-format", output_format, "GRM output format: binary or gz")
        ->check(CLI::IsMember({"binary", "gz"}));
    build->add_option("--rm-high-ld", command.rm_high_ld_,
                      "r^2 cutoff for the high-LD marker window, in (0, 1)");

    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        result.should_run_ = false;
        result.exit_code_ = error.get_exit_code();
        if (result.exit_code_ != 0) {
            result.exit_code_ = 2;
            result.error_message_ = error.what();
            return result;
        }
        result.help_text_ = app.help();
        return result;
    }

    // require_subcommand(1) already rejects zero and multiple actions at the
    // CLI11 layer; this strict count is the typed-side backstop.
    int parsed_actions = 0;
    for (const CLI::App* sub : {build}) {
        if (sub->parsed()) ++parsed_actions;
    }
    if (parsed_actions != 1) {
        result.exit_code_ = 2;
        result.error_message_ = "grm requires exactly one action: build";
        return result;
    }

    command.output_binary_ = output_format == "binary";

    // The Range validators cannot see through NaN, so the typed
    // post-validation re-checks every given float for finiteness.
    std::string error;
    if (command.xchr_ && command.dominance_) {
        error = "--xchr is not valid with --dominance: the dominance matrix cannot be "
                "computed for the X chromosome";
    } else if (build->get_option("--rm-high-ld")->count() > 0) {
        error = rm_high_ld_error(command.rm_high_ld_);
    }
    if (error.empty() && build->get_option("--maf")->count() > 0 && !std::isfinite(command.input_.maf_)) {
        error = "--maf must be a finite value in [0, 0.5]";
    }
    if (error.empty() && build->get_option("--max-maf")->count() > 0 &&
        (!std::isfinite(command.input_.max_maf_) || command.input_.max_maf_ <= 0.0)) {
        error = "--max-maf must be a finite value > 0";
    }
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    result.should_run_ = true;
    return result;
}

} // namespace cli
