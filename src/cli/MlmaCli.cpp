// Parser for the typed `mlma` command tree. It builds a typed
// cli::MlmaCommand with CLI11 and never serializes canonical legacy argv.

#include "cli/MlmaCli.h"

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <string>
#include <vector>

namespace cli {

MlmaParseResult parse_mlma_command(int argc, char* argv[]) {
    MlmaParseResult result;
    MlmaCommand& command = result.command_;

    CLI::App app{"Mixed model association analyses", "gcta mlma"};
    app.require_subcommand(1);

    std::string input_format = "binary";
    DosageOptionValues dosage_values;
    RegionFilterValues region_values;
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
        add_region_filter_options(*action, command.region_, region_values);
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
        action->add_option("--device", command.device_,
                           "Compute device for the association scan: cpu, cuda or metal")
            ->check(CLI::IsMember({"cpu", "cuda", "metal"}));
        action->add_option("--gpu-id", command.gpu_id_, "GPU device index (used with --device cuda or metal)")
            ->check(CLI::NonNegativeNumber);
        add_threads_option(*action, command.runtime_);
    }

    if (!parse_app_with_help(app, argc, argv, {model, loco}, result.exit_code_,
                             result.help_text_, result.error_message_)) {
        return result;
    }

    CLI::App* used = nullptr;
    if (!find_parsed_subcommand({model, loco},
                                "mlma requires exactly one action: model or loco", used,
                                result.error_message_)) {
        result.exit_code_ = 2;
        return result;
    }

    command.grm_.multi_grm_ = used->get_option("--mgrm")->count() > 0;
    command.grm_.input_binary_ = input_format == "binary";
    resolve_dosage_input(dosage_values, command.dosage_);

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
    // Shared dosage rules: the quality options require a dosage source, and
    // --chr/--autosome are inactive for one (like ld prune and blup-snp).
    if (error.empty()) error = validate_dosage_filters(*used, dosage_values);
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
    if (error.empty()) error = validate_maf_options(*used, command.input_);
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
    if (error.empty() && given_count(*used, "--gpu-id") > 0 && command.device_ != "cuda" &&
        command.device_ != "metal") {
        error = "--gpu-id requires --device cuda or --device metal";
    }
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    command.action_ = used == loco ? MlmaAction::Loco : MlmaAction::Model;
    result.should_run_ = true;
    return result;
}

} // namespace cli
