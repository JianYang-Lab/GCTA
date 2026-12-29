// Shared CLI11 parse helpers of the typed command families: the help and
// parse-error translation, the action-count backstop, the common option
// lookups and the cross-option rules every family applies verbatim.

#include "cli/CliParseUtils.h"

#include "infra/number_parsing.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <filesystem>
#include <memory>
#include <utility>

namespace cli {
namespace {

// CLI11 only processes a configuration file on the root app, so --config is
// registered there and every action falls through to it. Keys without a
// section belong to the selected action; explicit [section] headers are kept
// so one file can also address the command tree directly.
class ActionScopedConfig : public CLI::ConfigTOML {
  public:
    explicit ActionScopedConfig(std::string action) : action_(std::move(action)) {
    }

    std::vector<CLI::ConfigItem> from_config(std::istream& input) const override {
        std::vector<CLI::ConfigItem> config_items = CLI::ConfigTOML::from_config(input);
        if (action_.empty()) return config_items;
        for (CLI::ConfigItem& item : config_items) {
            if (item.parents.empty()) item.parents.push_back(action_);
        }
        return config_items;
    }

  private:
    std::string action_;
};

bool help_requested(int argc, char* argv[]) {
    for (int index = 1; index < argc; ++index) {
        const std::string token = argv[index];
        if (token == "--help" || token == "-h") return true;
    }
    return false;
}

std::string config_path_from_argv(int argc, char* argv[]) {
    for (int index = 1; index < argc; ++index) {
        const std::string token = argv[index];
        if (token == "--config") {
            return index + 1 < argc ? std::string(argv[index + 1]) : "";
        }
        if (token.rfind("--config=", 0) == 0) return token.substr(9);
    }
    return "";
}

// The action word of the family, or empty for an actionless family and for
// help. Only the family app owns options before the action (--config), so the
// first non-option token after it is the action word.
std::string selected_action(int argc, char* argv[], const std::vector<CLI::App*>& subcommands) {
    for (int index = 1; index < argc; ++index) {
        const std::string token = argv[index];
        if (token == "--config") {
            ++index;
            continue;
        }
        if (token.rfind("--config=", 0) == 0) continue;
        if (!token.empty() && token.front() == '-') continue;
        for (const CLI::App* sub : subcommands) {
            if (sub != nullptr && sub->get_name() == token) return token;
        }
        break;
    }
    return "";
}

} // namespace

bool parse_app_with_help(CLI::App& app, int argc, char* argv[],
                         const std::vector<CLI::App*>& subcommands, int& exit_code,
                         std::string& help_text, std::string& error_message) {
    app.config_formatter(std::make_shared<ActionScopedConfig>(selected_action(argc, argv, subcommands)));
    app.set_config("--config", "", "Read options from an INI/TOML configuration file");
    app.allow_config_extras(CLI::ConfigExtrasMode::Error);
    for (CLI::App* sub : subcommands) {
        if (sub == nullptr) continue;
        sub->fallthrough(true);
        sub->footer("Options may also be read from a file with --config <file>.");
    }

    // CLI11 defers a missing config file behind its required-option errors, so
    // the first diagnostic would name an unrelated option; check the path up
    // front while keeping help the highest-priority outcome.
    const std::string config_path = config_path_from_argv(argc, argv);
    std::error_code path_error;
    const bool config_is_file =
        !config_path.empty() && std::filesystem::is_regular_file(config_path, path_error);
    if (!help_requested(argc, argv) && !config_path.empty() && !config_is_file) {
        exit_code = 2;
        error_message = config_path + " was not readable (missing?)";
        return false;
    }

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

std::string validate_maf_options(const CLI::App& app, const GenotypeInputOptions& input) {
    if (given_count(app, "--maf") > 0 &&
        (!std::isfinite(input.maf_) || input.maf_ < 0.0 || input.maf_ > 0.5)) {
        return "--maf must be a finite value in [0, 0.5]";
    }
    if (given_count(app, "--max-maf") > 0 &&
        (!std::isfinite(input.max_maf_) || input.max_maf_ <= 0.0 || input.max_maf_ > 0.5)) {
        return "--max-maf must be a finite value in (0, 0.5]";
    }
    if (input.max_maf_ > 0.0 && input.maf_ > input.max_maf_) {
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
    // Full consumption and no locale detour; the finite check rejects the
    // NaN/Inf spellings the parser accepts.
    double parsed = 0.0;
    const char* first = text.data();
    const char* last = first + text.size();
    if (!infra::parse_double(first, last, parsed) || !std::isfinite(parsed) ||
        parsed < 1.0 || parsed > 10.0) {
        return "--genomic-control must be 'auto' or a finite value in [1, 10]";
    }
    enabled = true;
    value = parsed;
    return "";
}

std::string validate_dosage_quality_options(const CLI::App& app, const DosageOptionValues& values) {
    const bool dosage_given =
        !values.mach_.empty() || !values.mach_gz_.empty() || !values.beagle_.empty();
    if (!dosage_given &&
        (given_count(app, "--imput-rsq") > 0 || given_count(app, "--update-imput-rsq") > 0)) {
        return "--imput-rsq and --update-imput-rsq require dosage input";
    }
    return "";
}

std::string validate_dosage_filters(const CLI::App& app, const DosageOptionValues& values) {
    std::string error = validate_dosage_quality_options(app, values);
    if (!error.empty()) return error;
    const bool dosage_given =
        !values.mach_.empty() || !values.mach_gz_.empty() || !values.beagle_.empty();
    if (!dosage_given) return "";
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
