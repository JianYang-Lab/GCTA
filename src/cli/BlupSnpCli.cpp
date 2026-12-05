// Parser for the migration-period `next blup-snp` command. It builds a typed
// cli::BlupSnpCommand with CLI11 and never serializes canonical legacy argv;
// the legacy raw-flag path of gcta64 stays byte-identical and untouched.

#include "cli/BlupSnpCli.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <cstddef>
#include <string>

namespace cli {
namespace {

// Option counts the cross-option rules need; helpers that skip an option
// report count 0 so one check list covers the whole command.
std::size_t given_count(const CLI::App& app, const std::string& name) {
    const CLI::Option* option = app.get_option_no_throw(name);
    return option == nullptr ? 0 : option->count();
}

// Finiteness re-checks for the given float options: the Range validators
// cannot see through NaN, and --max-maf only has a one-sided rule.
std::string float_error(const CLI::App& app, const BlupSnpCommand& command) {
    if (given_count(app, "--maf") > 0 && !std::isfinite(command.input_.maf_)) {
        return "--maf must be a finite value in [0, 0.5]";
    }
    if (given_count(app, "--max-maf") > 0 &&
        (!std::isfinite(command.input_.max_maf_) || command.input_.max_maf_ <= 0.0)) {
        return "--max-maf must be a finite value > 0";
    }
    if (given_count(app, "--imput-rsq") > 0 && !std::isfinite(command.dosage_.imput_rsq_)) {
        return "--imput-rsq must be a finite value in [0, 1]";
    }
    return "";
}

// The legacy dosage readers ignore the chromosome filters and the imputation
// r^2 options have no PLINK role, so those combinations are usage errors up
// front instead of the legacy silent no-ops.
std::string dosage_error(const CLI::App& app, const DosageOptionValues& values) {
    const bool dosage_given = !values.mach_.empty() || !values.mach_gz_.empty() || !values.beagle_.empty();
    if (!dosage_given) {
        if (given_count(app, "--imput-rsq") > 0 || given_count(app, "--update-imput-rsq") > 0) {
            return "--imput-rsq and --update-imput-rsq require dosage input";
        }
        return "";
    }
    if (given_count(app, "--chr") > 0) {
        return "--chr is not valid with dosage input: the chromosome filters are inactive "
               "for dosage data";
    }
    if (given_count(app, "--autosome") > 0) {
        return "--autosome is not valid with dosage input: the chromosome filters are "
               "inactive for dosage data";
    }
    return "";
}

} // namespace

BlupSnpParseResult parse_blup_snp_command(int argc, char* argv[]) {
    BlupSnpParseResult result;
    BlupSnpCommand& command = result.command_;

    CLI::App app{"Predict SNP effects from individual BLUP solutions", "gcta64 next blup-snp"};
    app.add_option("indi-blup-file", command.indi_blup_file_, "File of individual BLUP solutions")
        ->required()
        ->check(CLI::ExistingFile);
    add_out_option(app, command.runtime_);
    DosageOptionValues values;
    add_dosage_input_options(app, command.input_, command.dosage_, values);
    add_autosome_num_option(app, command.input_);
    add_update_sex_option(app, command.input_);
    add_threads_option(app, command.runtime_);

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

    resolve_dosage_input(values, command.dosage_);
    std::string error = float_error(app, command);
    if (error.empty()) error = dosage_error(app, values);
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    result.should_run_ = true;
    return result;
}

} // namespace cli
