// Parser for the migration-period `next he` command tree. It builds a typed
// cli::HeCommand with CLI11 and never serializes canonical legacy argv; the
// legacy raw-flag path of gcta64 stays byte-identical and untouched.

#include "cli/HeCli.h"

#include <CLI/CLI.hpp>

#include <string>
#include <vector>

namespace cli {

HeParseResult parse_he_command(int argc, char* argv[]) {
    HeParseResult result;
    HeCommand& command = result.command_;

    CLI::App app{"HE regression estimation of the variance explained", "gcta64 next he"};
    app.require_subcommand(1);

    // The HE regressions read binary GRM streams only: no --input-format, no
    // GRM manipulation options, no covariate columns and no solver fields.
    // The univariate trait column keeps the legacy --mpheno modifier; the
    // bivariate trait pair is the positional argument and rejects it.
    auto* univariate = app.add_subcommand("univariate", "Univariate HE regression on one GRM or a GRM list");
    add_out_option(*univariate, command.runtime_);
    add_grm_file_options(*univariate, command.grm_);
    add_pheno_option(*univariate, command.pheno_);
    add_mpheno_option(*univariate, command.pheno_);
    add_sample_filter_options(*univariate, command.grm_);
    add_threads_option(*univariate, command.runtime_);

    auto* bivariate = app.add_subcommand("bivariate", "Bivariate HE regression of two traits on one GRM or a GRM list");
    add_out_option(*bivariate, command.runtime_);
    std::vector<int> trait_positions;
    bivariate->add_option("traits", trait_positions,
                          "The two trait columns in the phenotype file (1-based); omit for traits 1 and 2")
        ->expected(0, 2);
    add_grm_file_options(*bivariate, command.grm_);
    add_pheno_option(*bivariate, command.pheno_);
    add_sample_filter_options(*bivariate, command.grm_);
    add_threads_option(*bivariate, command.runtime_);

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
        // The help flag is inherited by every action; report the help of the
        // action that asked for it, or of the command tree itself.
        const CLI::App* helped = &app;
        for (const CLI::App* sub : {univariate, bivariate}) {
            if (sub->get_option("--help")->count() > 0) helped = sub;
        }
        result.help_text_ = helped->help();
        return result;
    }

    // require_subcommand(1) already rejects zero and multiple actions at the
    // CLI11 layer; this strict count is the typed-side backstop.
    CLI::App* used = nullptr;
    int parsed_actions = 0;
    for (CLI::App* sub : {univariate, bivariate}) {
        if (sub->parsed()) {
            used = sub;
            ++parsed_actions;
        }
    }
    if (parsed_actions != 1 || used == nullptr) {
        result.exit_code_ = 2;
        result.error_message_ = "he requires exactly one action: univariate or bivariate";
        return result;
    }

    command.grm_.multi_grm_ = used->get_option("--mgrm")->count() > 0;
    command.grm_.input_binary_ = true; // the HE regressions read binary GRM streams only

    // Option handles of the cross-option rules; the count tells given state
    // apart from the typed default. The trait column lives on the univariate
    // action only, so its count stays 0 when the bivariate action ran.
    const CLI::Option* mpheno = univariate->get_option("--mpheno");

    // The trait pair: zero or two positional integers >= 1 and different.
    std::string error;
    if (used == bivariate) {
        if (trait_positions.size() == 1) {
            error = "bivariate takes two trait positions, or none for traits 1 and 2";
        } else if (trait_positions.size() == 2) {
            if (trait_positions[0] < 1 || trait_positions[1] < 1) {
                error = "bivariate trait positions must be integers >= 1";
            } else if (trait_positions[0] == trait_positions[1]) {
                error = "the two bivariate trait positions must be different";
            } else {
                command.pheno_.selected_trait_ = trait_positions[0];
                command.second_trait_ = trait_positions[1];
            }
        }
    }
    if (error.empty() && mpheno->count() > 0 && command.pheno_.selected_trait_ < 1) {
        error = "--mpheno must be an integer >= 1";
    }
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    command.action_ = used == bivariate ? HeAction::Bivariate : HeAction::Univariate;
    result.should_run_ = true;
    return result;
}

} // namespace cli
