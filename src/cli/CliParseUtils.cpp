// Shared CLI11 parse helpers of the typed command families: the help and
// parse-error translation, the action-count backstop, the common option
// lookups and the cross-option rules every family applies verbatim.

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

#include <charconv>
#include <cmath>
#include <system_error>

namespace cli {

bool parse_app_with_help(CLI::App& app, int argc, char* argv[],
                         const std::vector<const CLI::App*>& subcommands, int& exit_code,
                         std::string& help_text, std::string& error_message) {
    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        exit_code = error.get_exit_code();
        if (exit_code != 0) {
            exit_code = 2;
            error_message = error.what();
            return false;
        }
        // The help flag is inherited by every action; report the help of the
        // action that asked for it, or of the command tree itself.
        const CLI::App* helped = &app;
        for (const CLI::App* sub : subcommands) {
            if (sub != nullptr && sub->get_option("--help")->count() > 0) helped = sub;
        }
        help_text = helped->help();
        return false;
    }
    exit_code = 0;
    return true;
}

bool find_parsed_subcommand(const std::vector<CLI::App*>& subcommands,
                            const std::string& family_error, CLI::App*& used,
                            std::string& error_message) {
    used = nullptr;
    int parsed_actions = 0;
    for (CLI::App* sub : subcommands) {
        if (sub != nullptr && sub->parsed()) {
            used = sub;
            ++parsed_actions;
        }
    }
    if (parsed_actions != 1 || used == nullptr) {
        error_message = family_error;
        return false;
    }
    return true;
}

std::size_t given_count(const CLI::App& app, const std::string& name) {
    const CLI::Option* option = app.get_option_no_throw(name);
    return option == nullptr ? 0 : option->count();
}

std::string non_finite_error(const CLI::Option* option, const std::string& message, double value) {
    if (option != nullptr && option->count() > 0 && !std::isfinite(value)) return message;
    return "";
}

std::string non_finite_list_error(const std::string& flag, const std::vector<double>& values) {
    for (const double value : values) {
        if (!std::isfinite(value)) return flag + " values must be finite numbers";
    }
    return "";
}

std::string validate_maf_options(const CLI::App& app, const GenotypeInputOptions& input,
                                 bool bound_max_maf_half, bool check_maf_order) {
    if (given_count(app, "--maf") > 0 &&
        (!std::isfinite(input.maf_) || input.maf_ < 0.0 || input.maf_ > 0.5)) {
        return "--maf must be a finite value in [0, 0.5]";
    }
    if (given_count(app, "--max-maf") > 0 &&
        (!std::isfinite(input.max_maf_) || input.max_maf_ <= 0.0 ||
         (bound_max_maf_half && input.max_maf_ > 0.5))) {
        return bound_max_maf_half ? "--max-maf must be a finite value in (0, 0.5]"
                                  : "--max-maf must be a finite value > 0";
    }
    if (check_maf_order && input.max_maf_ > 0.0 && input.maf_ > input.max_maf_) {
        return "--maf cannot exceed --max-maf";
    }
    return "";
}

void add_genomic_control_option(CLI::App& app, std::vector<std::string>& storage) {
    app.add_option("--genomic-control", storage,
                   "Genomic control: 'auto' or a finite value in [1, 10]")
        ->expected(1);
}

std::string parse_genomic_control_option(const std::vector<std::string>& storage, bool& enabled,
                                         double& value) {
    if (storage.empty()) return "";
    const std::string& text = storage.front();
    if (text == "auto") {
        enabled = true;
        value = -1.0;
        return "";
    }
    // from_chars with full consumption: unlike std::stod it has no locale
    // detour, and the finite check rejects the NaN/Inf spellings it accepts.
    double parsed = 0.0;
    const char* first = text.data();
    const char* last = first + text.size();
    const std::from_chars_result result = std::from_chars(first, last, parsed);
    if (result.ec != std::errc() || result.ptr != last || !std::isfinite(parsed) ||
        parsed < 1.0 || parsed > 10.0) {
        return "--genomic-control must be 'auto' or a finite value in [1, 10]";
    }
    enabled = true;
    value = parsed;
    return "";
}

std::string validate_dosage_filters(const CLI::App& app, const DosageOptionValues& values) {
    const bool dosage_given =
        !values.mach_.empty() || !values.mach_gz_.empty() || !values.beagle_.empty();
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
    if (given_count(app, "--dominance") > 0) {
        return "--dominance is not valid with dosage input: the dominance coding needs "
               "hard-call genotypes";
    }
    return "";
}

} // namespace cli
