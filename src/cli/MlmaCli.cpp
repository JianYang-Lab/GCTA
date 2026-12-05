// Parser for the typed `mlma` command tree. It builds a
// typed cli::MlmaCommand with CLI11 and never serializes canonical legacy
// argv; the legacy raw-flag path of gcta64 stays byte-identical and untouched.

#include "cli/MlmaCli.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <string>
#include <vector>

namespace cli {
namespace {

std::string non_finite_list_error(const std::string& flag, const std::vector<double>& values) {
    for (const double value : values) {
        if (!std::isfinite(value)) return flag + " values must be finite numbers";
    }
    return "";
}

} // namespace

MlmaParseResult parse_mlma_command(int argc, char* argv[]) {
    MlmaParseResult result;
    MlmaCommand& command = result.command_;

    CLI::App app{"Mixed model association analyses", "gcta64 mlma"};
    app.require_subcommand(1);

    std::string input_format = "binary";
    DosageOptionValues dosage_values;
    // Both actions share the full grammar: the required PLINK genotype input
    // with its keep/remove/marker filters, the optional GRM input with its
    // format spelling, the subtraction pair, the phenotype and covariate
    // slice, the MLMA solver fields and the runtime slice. The legacy MLMA
    // dispatch warned-disabled spellings (--grm-cutoff, --grm-adj, --dc,
    // --update-sex, --gxe) and the REML-only solver fields are not offered.
    auto* model = app.add_subcommand("model", "Ordinary MLM association analysis of every marker");
    auto* loco = app.add_subcommand("loco", "Leave-one-chromosome-out MLM association analysis");
    for (CLI::App* action : {model, loco}) {
        add_out_option(*action, command.runtime_);
        add_dosage_input_options(*action, command.input_, command.dosage_, dosage_values);
        add_optional_grm_file_options(*action, command.grm_);
        action->add_option("--input-format", input_format, "GRM file format: binary or gz")
            ->check(CLI::IsMember({"binary", "gz"}));
        action->add_option("--subtract-grm", command.subtract_grm_file_,
                           "Secondary GRM prefix the primary --grm subtracts");
        action->add_flag("--inbred", command.inbred_,
                         "Construct the GRM with the inbred diagonal (no --grm/--mgrm)");
        add_pheno_option(*action, command.pheno_);
        add_mpheno_option(*action, command.pheno_);
        add_covariate_options(*action, command.pheno_);
        std::vector<int> lrt_drop;
        add_reml_solver_options(*action, command.solver_, lrt_drop, RemlSolverScope::Mlma);
        action->add_flag("--no-adjust-covariates", command.no_adjust_covariates_,
                         "Skip the covariate pre-adjustment of the phenotype");
        add_threads_option(*action, command.runtime_);
    }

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
        for (const CLI::App* sub : {model, loco}) {
            if (sub->get_option("--help")->count() > 0) helped = sub;
        }
        result.help_text_ = helped->help();
        return result;
    }

    // require_subcommand(1) already rejects zero and multiple actions at the
    // CLI11 layer; this strict count is the typed-side backstop.
    CLI::App* used = nullptr;
    int parsed_actions = 0;
    for (CLI::App* sub : {model, loco}) {
        if (sub->parsed()) {
            used = sub;
            ++parsed_actions;
        }
    }
    if (parsed_actions != 1 || used == nullptr) {
        result.exit_code_ = 2;
        result.error_message_ = "mlma requires exactly one action: model or loco";
        return result;
    }

    command.grm_.multi_grm_ = used->get_option("--mgrm")->count() > 0;
    command.grm_.input_binary_ = input_format == "binary";

    // Option handles of the cross-option rules; the counts tell given state
    // apart from the typed defaults.
    const CLI::Option* input_format_option = used->get_option("--input-format");
    const CLI::Option* subtract_grm = used->get_option("--subtract-grm");
    const CLI::Option* priors = used->get_option("--priors");
    const CLI::Option* priors_var = used->get_option("--priors-var");
    const CLI::Option* fixed_var = used->get_option("--fixed-var");
    const CLI::Option* diag_mul = used->get_option("--diag-mul");
    const CLI::Option* mpheno = used->get_option("--mpheno");

    // The Range validators cannot see through NaN, so the typed
    // post-validation re-checks every given float for finiteness.
    std::string error;
    if (error.empty() && mpheno->count() > 0 && command.pheno_.selected_trait_ < 1) {
        error = "--mpheno must be an integer >= 1";
    }
    if (error.empty() && subtract_grm->count() > 0) {
        if (command.grm_.multi_grm_) {
            // The legacy path hard-errored at runtime (exit 1, after the log
            // opened); the new CLI rejects the pair rule at parse time.
            error = "--subtract-grm cannot be used in combination with --mgrm";
        } else if (command.grm_.grm_file_.empty()) {
            // A subtraction without the primary GRM cannot take effect: the
            // pair is --grm plus --subtract-grm.
            error = "--subtract-grm requires the primary --grm option";
        }
    }
    if (error.empty() && used->get_option("--inbred")->count() > 0 && !command.grm_.grm_file_.empty()) {
        // The inbred diagonal spells how the constructed GRM is built; with a
        // GRM input nothing is constructed and the spelling must not silently
        // do nothing.
        error = "--inbred constructs the GRM from the genotypes and cannot be "
                "used in combination with --grm or --mgrm";
    }
    if (error.empty() && input_format_option->count() > 0 && command.grm_.grm_file_.empty()) {
        // The format spells how the GRM files are read; without a GRM input
        // the workflow constructs the GRM from the genotypes and the spelling
        // must not silently do nothing.
        error = "--input-format requires a GRM input: pass --grm <prefix> or --mgrm <list>";
    }
    if (error.empty() && used->get_option("--maf")->count() > 0 && !std::isfinite(command.input_.maf_)) {
        error = "--maf must be a finite value in [0, 0.5]";
    }
    if (error.empty() && used->get_option("--max-maf")->count() > 0 &&
        (!std::isfinite(command.input_.max_maf_) || command.input_.max_maf_ <= 0.0)) {
        error = "--max-maf must be a finite value > 0";
    }
    if (error.empty() && priors_var->count() > 0 && fixed_var->count() > 0) {
        // Both spellings fill one value list; the combination is rejected
        // instead of silently concatenated, as in the REML command.
        error = "--priors-var and --fixed-var are mutually exclusive: "
                "--fixed-var fixes the variance components at its values";
    }
    if (error.empty() && priors->count() > 0) {
        error = non_finite_list_error("--priors", command.solver_.prior_proportions_);
        if (error.empty()) {
            for (const double value : command.solver_.prior_proportions_) {
                if (value > 1.0 || value < -10.0) {
                    error = "--priors values must be finite values in [-10, 1]";
                    break;
                }
            }
        }
    }
    // Negative initial variances stay accepted, as in the legacy path.
    if (error.empty() && priors_var->count() > 0) {
        error = non_finite_list_error("--priors-var", command.solver_.prior_variances_);
    }
    if (error.empty() && fixed_var->count() > 0) {
        command.solver_.fixed_variance_ = true;
        error = non_finite_list_error("--fixed-var", command.solver_.prior_variances_);
    }
    if (error.empty() && diag_mul->count() > 0 && !std::isfinite(command.solver_.diagonal_multiplier_)) {
        error = "--diag-mul must be a finite value";
    }
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    command.action_ = used == loco ? MlmaAction::Loco : MlmaAction::Model;
    resolve_dosage_input(dosage_values, command.dosage_);
    result.should_run_ = true;
    return result;
}

} // namespace cli
