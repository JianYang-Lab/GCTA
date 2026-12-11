// Typed parser for `simu`; runtime seed initialization stays in the
// runner so parsing remains deterministic and free of data or logger state.

#include "cli/SimulationCli.h"

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <limits>
#include <string>

namespace cli {
namespace {

void add_shared_options(CLI::App& sub, SimulationCommand& command, DosageOptionValues& dosage_values,
                        RegionFilterValues& region_values) {
    add_out_option(sub, command.runtime_);
    // The raw simulation dispatch read the dosage sources through the shared
    // data slice alongside the PLINK input.
    add_dosage_input_options(sub, command.input_, command.dosage_, dosage_values);
    add_region_filter_options(sub, command.region_, region_values);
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
    std::string error = non_finite_error(used.get_option("--hsq"),
                                         "--hsq must be a finite value in [0, 1]",
                                         command.heritability_);
    if (error.empty()) error = validate_maf_options(used, command.input_);
    if (error.empty() && command.seed_set_ &&
        (!std::isfinite(command.seed_) || command.seed_ <= 100.0 ||
         command.seed_ > static_cast<double>(std::numeric_limits<int>::max()))) {
        return "--seed must be a finite value in (100, INT_MAX]";
    }
    if (error.empty() && command.output_causal_ && !command.em_bayes_b_) {
        return "--output-causal requires --em-bayes-b";
    }
    return error;
}

} // namespace

SimulationParseResult parse_simulation_command(int argc, char* argv[]) {
    SimulationParseResult result;
    SimulationCommand& command = result.command_;

    CLI::App app{"GWAS simulation from real genotypes", "gcta64 simu"};
    app.require_subcommand(1);

    DosageOptionValues dosage_values;
    RegionFilterValues region_values;
    auto* qt = app.add_subcommand("qt", "Simulate a quantitative trait");
    add_shared_options(*qt, command, dosage_values, region_values);

    auto* cc = app.add_subcommand("cc", "Simulate a case-control trait");
    add_shared_options(*cc, command, dosage_values, region_values);
    cc->add_option("cases", command.case_count_, "Number of cases")->required()->check(CLI::Range(10, std::numeric_limits<int>::max()));
    cc->add_option("controls", command.control_count_, "Number of controls")->required()->check(CLI::Range(10, std::numeric_limits<int>::max()));
    cc->add_option("--prevalence", command.prevalence_, "Disease prevalence")
        ->check(CLI::Range(0.0001, 0.5));

    if (!parse_app_with_help(app, argc, argv, {qt, cc}, result.exit_code_, result.help_text_,
                             result.error_message_)) {
        return result;
    }

    CLI::App* used = nullptr;
    if (!find_parsed_subcommand({qt, cc},
                                "simu requires exactly one action: qt or cc <cases> <controls>", used,
                                result.error_message_)) {
        result.exit_code_ = 2;
        return result;
    }

    command.action_ = used == qt ? SimulationAction::Qt : SimulationAction::Cc;
    command.seed_set_ = used->get_option("--seed")->count() > 0;
    resolve_dosage_input(dosage_values, command.dosage_);

    std::string error = shared_error(*used, command);
    if (error.empty()) error = resolve_region_filters(*used, region_values, command.region_);
    if (error.empty() && !command.dosage_.dose_file_.empty()) {
        // The dosage reader applies the single-SNP pair only; the region
        // windows belong to the PLINK marker table.
        for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp",
                                        "--extract-region-bp", "--exclude-region-bp"}) {
            if (given_count(*used, flag) > 0) {
                error = flag + " is not valid with dosage input";
                break;
            }
        }
    }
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
