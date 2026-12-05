// Parser for the migration-period `next erm` and `next ecojo` commands.
// It fills typed analysis configurations directly and never serializes legacy argv.

#include "cli/EqtlCli.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <string>

namespace cli {

EqtlParseResult parse_eqtl_command(int argc, char* argv[]) {
    EqtlParseResult result;
    if (argc < 1) {
        result.exit_code_ = 2;
        result.error_message_ = "eQTL requires an erm or ecojo command";
        return result;
    }
    const std::string command_word(argv[0]);
    EqtlCommand& command = result.command_;
    const bool is_erm = command_word == "erm";
    const bool is_ecojo = command_word == "ecojo";
    if (!is_erm && !is_ecojo) {
        result.exit_code_ = 2;
        result.error_message_ = "eQTL requires an erm or ecojo command";
        return result;
    }

    CLI::App app{is_erm ? "Expression relationship matrix construction" : "Expression conditional and joint analysis",
                 is_erm ? "gcta64 next erm" : "gcta64 next ecojo"};
    std::string format = "binary";
    CLI::App* select = nullptr;
    CLI::App* blup = nullptr;
    if (is_erm) {
        add_out_option(app, command.runtime_);
        app.add_option("--efile", command.erm_.expression_file_, "Expression data file")
            ->required()
            ->check(CLI::ExistingFile);
        app.add_option("--algorithm", command.erm_.algorithm_, "ERM algorithm: 1 standardized, 2 centered, 3 individual")
            ->check(CLI::Range(1, 3));
        app.add_option("--output-format", format, "Output format: binary or gz")
            ->check(CLI::IsMember({"binary", "gz"}));
        add_threads_option(app, command.runtime_);
    } else {
        app.require_subcommand(1);
        select = app.add_subcommand("select", "Select independent expression association signals");
        blup = app.add_subcommand("blup", "Joint BLUP analysis of expression association signals");
        for (CLI::App* action : {select, blup}) {
            add_out_option(*action, command.runtime_);
            action->add_option("summary-file", command.ecojo_.summary_file_, "EWAS summary data file")
                ->required()
                ->check(CLI::ExistingFile);
            auto* input = action->add_option_group("expression input", "exactly one of --efile or --e-cor");
            input->add_option("--efile", command.ecojo_.expression_file_, "Expression data file")
                ->check(CLI::ExistingFile);
            input->add_option("--e-cor", command.ecojo_.correlation_file_, "Expression correlation matrix file")
                ->check(CLI::ExistingFile);
            input->require_option(1);
            add_threads_option(*action, command.runtime_);
        }
        select->add_option("--p-cutoff", command.ecojo_.p_cutoff_, "Selection p-value cutoff")
            ->check(CLI::Range(0.0, 0.05));
        select->add_option("--collinearity", command.ecojo_.collinear_, "Maximum collinearity")
            ->check(CLI::Range(0.01, 1.0));
        blup->add_option("lambda", command.ecojo_.lambda_, "BLUP lambda")
            ->required()
            ->check(CLI::Range(0.01, 0.99));
    }

    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        result.exit_code_ = error.get_exit_code();
        if (result.exit_code_ != 0) {
            result.exit_code_ = 2;
            result.error_message_ = error.what();
            return result;
        }
        const CLI::App* helped = &app;
        if (select != nullptr && select->get_option("--help")->count() > 0) helped = select;
        if (blup != nullptr && blup->get_option("--help")->count() > 0) helped = blup;
        result.help_text_ = helped->help();
        return result;
    }

    std::string error;
    if (is_erm) {
        command.action_ = EqtlAction::Erm;
        command.erm_.out_ = command.runtime_.out_;
        command.erm_.expression_file_given_ = app.get_option("--efile")->count() > 0;
        command.erm_.output_binary_ = format == "binary";
    } else {
        CLI::App* used = nullptr;
        int parsed_actions = 0;
        for (CLI::App* action : {select, blup}) {
            if (action->parsed()) {
                used = action;
                ++parsed_actions;
            }
        }
        if (parsed_actions != 1 || used == nullptr) {
            error = "ecojo requires exactly one action: select or blup";
        } else {
            command.action_ = used == select ? EqtlAction::EcojoSelect : EqtlAction::EcojoBlup;
            command.ecojo_.action_ = used == select ? EcojoAction::Select : EcojoAction::Blup;
            command.ecojo_.out_ = command.runtime_.out_;
            command.ecojo_.summary_file_given_ = used->get_option("summary-file")->count() > 0;
            command.ecojo_.expression_file_given_ = used->get_option("--efile")->count() > 0;
            command.ecojo_.correlation_file_given_ = used->get_option("--e-cor")->count() > 0;
            if (used == select && !command.ecojo_.expression_file_given_) {
                error = "ecojo select requires --efile; --e-cor is only valid for ecojo blup";
            }
            if (error.empty() && used == select &&
                (!std::isfinite(command.ecojo_.p_cutoff_) || command.ecojo_.p_cutoff_ <= 0.0)) {
                error = "--p-cutoff must be a finite value in (0, 0.05]";
            }
            if (error.empty() && used == select && !std::isfinite(command.ecojo_.collinear_)) {
                error = "--collinearity must be finite";
            }
            if (error.empty() && used == blup && !std::isfinite(command.ecojo_.lambda_)) {
                error = "lambda must be finite";
            }
        }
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
