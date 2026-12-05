// Typed parser for `simu`; runtime seed initialization stays in the
// runner so parsing remains deterministic and free of data or logger state.

#include "cli/SimulationCli.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <limits>
#include <string>

namespace cli {
namespace {

void add_shared_options(CLI::App& sub, SimulationCommand& command, DosageOptionValues& dosage_values) {
    add_out_option(sub, command.runtime_);
    // The raw simulation dispatch read the dosage sources through the shared
    // data slice alongside the PLINK input.
    add_dosage_input_options(sub, command.input_, command.dosage_, dosage_values);
    add_autosome_num_option(sub, command.input_);
    add_threads_option(sub, command.runtime_);
    sub.add_option("--causal", command.causal_file_, "File of causal loci and optional effects")
        ->required()
        ->check(CLI::ExistingFile);
    sub.add_option("--rep", command.replicates_, "Number of simulation replicates")
        ->check(CLI::Range(1, 10000));
    sub.add_option("--hsq", command.heritability_, "Heritability")->check(CLI::Range(0.0, 1.0));
    sub.add_option("--seed", command.seed_, "Finite random seed greater than 100");
    sub.add_option("--effect-model", command.effect_model_, "Effect model: 0 or 1")
        ->check(CLI::IsMember({0, 1}));
    sub.add_flag("--em-bayes-b", command.em_bayes_b_, "Write emBayesB output");
    sub.add_flag("--output-causal", command.output_causal_, "Retain causal loci in emBayesB output");
}

std::string shared_error(const CLI::App& used, const SimulationCommand& command) {
    if (!std::isfinite(command.heritability_)) return "--hsq must be a finite value in [0, 1]";
    if (used.get_option("--maf")->count() > 0 && !std::isfinite(command.input_.maf_)) {
        return "--maf must be a finite value in [0, 0.5]";
    }
    if (used.get_option("--max-maf")->count() > 0 &&
        (!std::isfinite(command.input_.max_maf_) || command.input_.max_maf_ <= 0.0)) {
        return "--max-maf must be a finite value > 0";
    }
    if (command.seed_set_ &&
        (!std::isfinite(command.seed_) || command.seed_ <= 100.0 ||
         command.seed_ > static_cast<double>(std::numeric_limits<int>::max()))) {
        return "--seed must be a finite value in (100, INT_MAX]";
    }
    if (command.output_causal_ && !command.em_bayes_b_) {
        return "--output-causal requires --em-bayes-b";
    }
    return "";
}

} // namespace

SimulationParseResult parse_simulation_command(int argc, char* argv[]) {
    SimulationParseResult result;
    SimulationCommand& command = result.command_;

    CLI::App app{"GWAS simulation from real genotypes", "gcta64 simu"};
    app.require_subcommand(1);

    DosageOptionValues dosage_values;
    auto* qt = app.add_subcommand("qt", "Simulate a quantitative trait");
    add_shared_options(*qt, command, dosage_values);

    auto* cc = app.add_subcommand("cc", "Simulate a case-control trait");
    add_shared_options(*cc, command, dosage_values);
    cc->add_option("cases", command.case_count_, "Number of cases")->required()->check(CLI::Range(10, std::numeric_limits<int>::max()));
    cc->add_option("controls", command.control_count_, "Number of controls")->required()->check(CLI::Range(10, std::numeric_limits<int>::max()));
    cc->add_option("--prevalence", command.prevalence_, "Disease prevalence")
        ->check(CLI::Range(0.0001, 0.5));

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
        for (const CLI::App* sub : {qt, cc}) {
            if (sub->get_option("--help")->count() > 0) helped = sub;
        }
        result.help_text_ = helped->help();
        return result;
    }

    CLI::App* used = nullptr;
    int parsed_actions = 0;
    for (CLI::App* sub : {qt, cc}) {
        if (sub->parsed()) {
            used = sub;
            ++parsed_actions;
        }
    }
    if (parsed_actions != 1 || used == nullptr) {
        result.exit_code_ = 2;
        result.error_message_ = "simu requires exactly one action: qt or cc <cases> <controls>";
        return result;
    }

    command.action_ = used == qt ? SimulationAction::Qt : SimulationAction::Cc;
    command.seed_set_ = used->get_option("--seed")->count() > 0;
    resolve_dosage_input(dosage_values, command.dosage_);

    std::string error = shared_error(*used, command);
    if (error.empty() && command.dosage_.dose_file_.empty() &&
        (used->get_option("--imput-rsq")->count() > 0 || used->get_option("--update-imput-rsq")->count() > 0)) {
        error = "--imput-rsq and --update-imput-rsq require dosage input";
    }
    if (error.empty() && used == cc && !std::isfinite(command.prevalence_)) {
        error = "--prevalence must be a finite value in [0.0001, 0.5]";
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
