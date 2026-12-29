// Parser for the typed `reml` command tree. It builds a typed
// cli::RemlCommand with CLI11 and never serializes canonical legacy argv.

#include "cli/RemlCli.h"

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <string>
#include <vector>

namespace cli {

RemlParseResult parse_reml_command(int argc, char* argv[]) {
    RemlParseResult result;
    RemlCommand& command = result.command_;

    CLI::App app{"REML variance-component estimation", "gcta reml"};
    app.require_subcommand(1);

    auto* univariate = app.add_subcommand(
        "univariate", "Univariate REML on one GRM, a GRM list, or no GRM (the null model)");
    add_out_option(*univariate, command.runtime_);
    std::string input_format = "binary";
    // The legacy --reml without --grm/--mgrm fitted the null model y = Xb + e.
    add_grm_input_options(*univariate, command.grm_, input_format, false);
    add_pheno_covar_options(*univariate, command.pheno_);
    std::vector<int> lrt_drop;
    add_reml_solver_options(*univariate, command.solver_, lrt_drop, RemlSolverScope::Univariate);
    univariate->add_option("--gxqe", command.quantitative_environment_file_,
                           "File of quantitative environmental factors for the GxE interactions")
        ->check(CLI::ExistingFile);
    univariate->add_option("--gxe", command.environment_file_,
                           "File of discrete environmental factors for the GxE interactions")
        ->check(CLI::ExistingFile);
    univariate->add_option("--res-diag", command.weight_file_,
                           "File of individual weights for the residual diagonal")
        ->check(CLI::ExistingFile);
    univariate->add_option("--prevalence", command.prevalence_,
                           "Disease prevalence for the liability-scale transformation");
    add_threads_option(*univariate, command.runtime_);

    auto* bivariate = app.add_subcommand("bivariate", "Bivariate REML of two traits on one GRM or a GRM list");
    add_out_option(*bivariate, command.runtime_);
    std::vector<int> trait_positions;
    bivariate->add_option("traits", trait_positions,
                          "The two trait columns in the phenotype file (1-based); omit for traits 1 and 2")
        ->expected(0, 2);
    add_grm_input_options(*bivariate, command.grm_, input_format);
    add_pheno_option(*bivariate, command.pheno_);
    add_covariate_options(*bivariate, command.pheno_);
    add_reml_solver_options(*bivariate, command.solver_, lrt_drop, RemlSolverScope::Bivariate);
    std::vector<double> bivariate_prevalences;
    bivariate->add_option("--prevalence", bivariate_prevalences,
                          "Disease prevalences for the liability-scale transformation: "
                          "one value for both traits or one value per trait")
        ->expected(1, 2);
    bivariate->add_flag("--ignore-residual-covariance", command.ignore_residual_covariance_,
                        "Drop the residual covariance between the traits");
    bivariate->add_option("--fixed-correlation", command.fixed_correlation_values_,
                          "Fix the genetic correlations at these values (one per GRM), each in [-1, 1]");
    bivariate->add_flag("--no-correlation-constrain", command.no_correlation_constraint_,
                        "Drop the 2x2 positive-definite constraint on the trait correlations");
    add_threads_option(*bivariate, command.runtime_);

    if (!parse_app_with_help(app, argc, argv, {univariate, bivariate}, result.exit_code_,
                             result.help_text_, result.error_message_)) {
        return result;
    }

    CLI::App* used = nullptr;
    if (!find_parsed_subcommand({univariate, bivariate},
                                "reml requires exactly one action: univariate or bivariate", used,
                                result.error_message_)) {
        result.exit_code_ = 2;
        return result;
    }

    const bool multi_grm = used->get_option("--mgrm")->count() > 0;
    const bool has_grm = multi_grm || used->get_option("--grm")->count() > 0;
    command.grm_.multi_grm_ = multi_grm;
    command.grm_.input_binary_ = input_format == "binary";

    // Option handles of the cross-option rules; the counts tell given state
    // apart from the typed defaults.
    const CLI::Option* grm_cutoff = used->get_option("--grm-cutoff");
    const CLI::Option* grm_adj = used->get_option("--grm-adj");
    const CLI::Option* dc = used->get_option("--dc");
    const CLI::Option* priors = used->get_option("--priors");
    const CLI::Option* priors_var = used->get_option("--priors-var");
    const CLI::Option* fixed_var = used->get_option("--fixed-var");
    const CLI::Option* est_fix_varcov = used->get_option("--est-fix-varcov");
    const CLI::Option* diag_mul = used->get_option("--diag-mul");
    const CLI::Option* prevalence = used->get_option("--prevalence");
    // The univariate-only and bivariate-only options are fetched from their
    // own subcommand so the handles exist for either parsed action; their
    // counts stay 0 unless that action ran.
    const CLI::Option* mpheno = univariate->get_option("--mpheno");
    const CLI::Option* no_lrt = univariate->get_option("--no-lrt");
    const CLI::Option* lrt = univariate->get_option("--lrt");
    const CLI::Option* fixed_correlation = bivariate->get_option("--fixed-correlation");

    // The Range validators cannot see through NaN, so the typed
    // post-validation re-checks every given float for finiteness.
    std::string error;
    if (used == bivariate && trait_positions.size() == 1) {
        error = "bivariate takes two trait positions, or none for traits 1 and 2";
    }
    if (error.empty() && used == bivariate && trait_positions.size() == 2) {
        if (trait_positions[0] < 1 || trait_positions[1] < 1) {
            error = "bivariate trait positions must be integers >= 1";
        } else if (trait_positions[0] == trait_positions[1]) {
            error = "the two bivariate trait positions must be different";
        } else {
            command.pheno_.selected_trait_ = trait_positions[0];
            command.second_trait_ = trait_positions[1];
        }
    }
    if (error.empty() && grm_cutoff->count() > 0 &&
        (!std::isfinite(command.grm_.cutoff_) || command.grm_.cutoff_ < 0.0 || command.grm_.cutoff_ > 2.0)) {
        error = "--grm-cutoff must be a finite value in [0, 2]";
    }
    if (error.empty() && grm_adj->count() > 0 &&
        (!std::isfinite(command.grm_.adjustment_factor_) || command.grm_.adjustment_factor_ < 0.0 ||
         command.grm_.adjustment_factor_ > 1.0)) {
        error = "--grm-adj must be a finite value in [0, 1]";
    }
    if (error.empty() && dc->count() > 0 && command.grm_.sex_file_.empty()) {
        // The legacy path hard-errored at runtime (exit 1, after the log
        // opened); the new CLI rejects the missing companion at parse time.
        error = "--dc requires the sex information of the individuals: pass --update-sex <file>";
    }
    if (error.empty() && mpheno->count() > 0 && command.pheno_.selected_trait_ < 1) {
        error = "--mpheno must be an integer >= 1";
    }
    if (error.empty() && priors_var->count() > 0 && fixed_var->count() > 0) {
        // The legacy path appended both value lists into one; the lists serve
        // one purpose (initial or fixed component values), so the combination
        // is rejected instead of silently concatenated.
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
    if (error.empty() && no_lrt->count() > 0 && lrt->count() > 0) {
        // The legacy result depended on the flag order; the explicit list
        // always means the test runs, so the combination is rejected.
        error = "--no-lrt and --lrt are mutually exclusive";
    }
    if (error.empty() && lrt->count() > 0) {
        for (const int value : lrt_drop) {
            if (value < 1) {
                error = "--lrt components must be integers >= 1";
                break;
            }
        }
    }
    if (error.empty() && lrt->count() > 0) {
        command.solver_.no_likelihood_ratio_test_ = false;
        command.solver_.reduced_component_drop_ = lrt_drop;
    } else if (error.empty() && used == univariate && no_lrt->count() == 0) {
        // The multi-GRM default turns the likelihood-ratio test off; an
        // explicit --lrt above re-enables it with its component list. The
        // bivariate workflow has no likelihood-ratio fields and always runs
        // without the test.
        command.solver_.no_likelihood_ratio_test_ = multi_grm;
    }
    if (error.empty() && est_fix_varcov->count() > 0) {
        command.solver_.estimate_fixed_effects_ = true;
    }
    if (error.empty() && diag_mul->count() > 0 && !std::isfinite(command.solver_.diagonal_multiplier_)) {
        error = "--diag-mul must be a finite value";
    }
    if (error.empty() && command.solver_.cross_validation_ && command.solver_.predict_random_effects_) {
        // The legacy path silently dropped --reml-pred-rand behind --cvblup;
        // the new CLI states the suppression as a conflict instead.
        error = "--pred-rand and --cvblup are mutually exclusive: "
                "--cvblup also writes the individual random-effect estimates";
    }
    if (error.empty() && used == bivariate && command.solver_.cross_validation_) {
        // The legacy bivariate handler disabled --cvblup with a warning and
        // the bivariate workflow has no cross-validation step: its dense
        // component list is empty, which the step indexed.
        error = "--cvblup is a univariate option: the bivariate action has no cross-validation";
    }
    if (error.empty() && prevalence->count() > 0) {
        if (used == bivariate) {
            // The bivariate prevalence covers both traits: one value fills
            // both workflow fields, two values fill them separately. The
            // bounds are inclusive, as in the legacy bivariate handler.
            for (const double value : bivariate_prevalences) {
                if (!std::isfinite(value) || value < 0.0 || value > 1.0) {
                    error = "--prevalence must be a finite value in [0, 1]";
                    break;
                }
            }
            if (error.empty()) {
                command.prevalence_ = bivariate_prevalences[0];
                command.second_prevalence_ = bivariate_prevalences.size() == 2 ? bivariate_prevalences[1]
                                                                               : bivariate_prevalences[0];
            }
        } else if (!std::isfinite(command.prevalence_) || command.prevalence_ <= 0.0 ||
                   command.prevalence_ >= 1.0) {
            error = "--prevalence must be a finite value in (0, 1)";
        }
    }
    if (error.empty() && fixed_correlation->count() > 0) {
        error = non_finite_list_error("--fixed-correlation", command.fixed_correlation_values_);
        if (error.empty()) {
            for (const double value : command.fixed_correlation_values_) {
                if (value > 1.0 || value < -1.0) {
                    error = "--fixed-correlation values must be finite values in [-1, 1]";
                    break;
                }
            }
        }
    }
    if (error.empty() && used == univariate && !has_grm) {
        // The null model has no GRM to prune, adjust, parameterize, test or
        // predict from. The legacy path silently dropped these modifiers when
        // neither --grm nor --mgrm was given; the typed command rejects them.
        for (const std::string& flag : {"--grm-cutoff", "--grm-adj", "--dc", "--update-sex", "--input-format",
                                        "--gxe", "--pred-rand", "--cvblup", "--lrt", "--no-lrt", "--bending",
                                        "--diag-one", "--within-family"}) {
            if (used->get_option(flag)->count() > 0) {
                error = flag + " requires a GRM input: pass --grm or --mgrm";
                break;
            }
        }
    }
    if (error.empty() && used->get_option("--gpu-id")->count() > 0 && command.solver_.device_ != "cuda") {
        error = "--gpu-id requires --device cuda";
    }
    if (error.empty() && command.solver_.device_ == "cuda" && command.solver_.within_family_) {
        error = "--device cuda is not supported with --within-family (sparse LDLT runs on CPU)";
    }
    if (error.empty() && command.solver_.device_ == "cuda" && command.solver_.inversion_method_ > 1) {
        error = "--device cuda supports Cholesky inversion (--inversion 0 or 1) only";
    }
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    command.action_ = used == bivariate ? RemlAction::Bivariate : RemlAction::Univariate;
    result.should_run_ = true;
    return result;
}

} // namespace cli
