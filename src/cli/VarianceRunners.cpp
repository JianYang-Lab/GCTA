#include "analysis/he/HEAnalysis.h"
#include "analysis/reml/BivariateREMLWorkflow.h"
#include "analysis/reml/SNPBLUPWorkflow.h"
#include "analysis/reml/UnivariateREMLWorkflow.h"

#include "cli/BlupSnpCli.h"
#include "cli/CliRuntime.h"
#include "cli/HeCli.h"
#include "cli/RemlCli.h"
#include "cli/SharedLoaderOptions.h"
#include "cli/TypedRunners.h"

#include "data/individual/GenotypeData.h"

#include "infra/Logger.h"

#include "linalg/ExecutionContext.hpp"

#include <iostream>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace {

gcta_linalg::ExecutionContext reml_execution_context(const cli::RemlSolverOptions& solver) {
    gcta_linalg::ExecutionContext context;
    context.backend = solver.device_ == "cuda" ? gcta_linalg::BackendKind::Cuda : gcta_linalg::BackendKind::Cpu;
    context.device_id = solver.gpu_id_;
    // The inversion reaches its backend only after the GRM is read; a device
    // that cannot run is reported before that work starts.
    gcta_linalg::require_backend(context);
    return context;
}

// The bivariate mapping mirrors the legacy --reml-bivar dispatch field for
// field; the likelihood-ratio test has no bivariate workflow fields and the
// legacy entry point always ran without it.
void run_bivariate_reml_command(const cli::RemlCommand& command) {
    bivariate_reml_workflow::Options options;
    options.grm_file_ = command.grm_.grm_file_;
    options.multi_grm_ = command.grm_.multi_grm_;
    options.input_binary_ = command.grm_.input_binary_;
    options.phenotype_file_ = command.pheno_.phenotype_file_;
    options.selected_trait_ = command.pheno_.selected_trait_;
    options.second_trait_ = command.second_trait_;
    options.quantitative_covariate_file_ = command.pheno_.quantitative_covariate_file_;
    options.covariate_file_ = command.pheno_.covariate_file_;
    options.keep_file_ = command.grm_.keep_file_;
    options.remove_file_ = command.grm_.remove_file_;
    options.sex_file_ = command.grm_.sex_file_;
    options.cutoff_ = command.grm_.cutoff_;
    options.adjustment_factor_ = command.grm_.adjustment_factor_;
    options.dosage_compensation_ = command.grm_.dosage_compensation_;
    options.predict_random_effects_ = command.solver_.predict_random_effects_;
    options.estimate_fixed_effects_ = command.solver_.estimate_fixed_effects_;
    options.estimate_fixed_effect_variance_ = command.solver_.estimate_fixed_effect_variance_;
    options.reml_method_ = command.solver_.algorithm_;
    options.max_iterations_ = command.solver_.max_iterations_;
    options.inversion_.method_ = command.solver_.inversion_method_;
    options.inversion_.diagonal_adjustment_ = command.solver_.diagonal_adjustment_;
    options.inversion_.diagonal_multiplier_ = command.solver_.diagonal_multiplier_;
    options.inversion_.execution_context_ = reml_execution_context(command.solver_);
    options.prior_proportions_ = command.solver_.prior_proportions_;
    options.prior_variances_ = command.solver_.prior_variances_;
    options.prevalence_ = command.prevalence_;
    options.second_prevalence_ = command.second_prevalence_;
    options.no_constraint_ = command.solver_.no_constraint_;
    options.ignore_residual_covariance_ = command.ignore_residual_covariance_;
    options.fixed_correlation_values_ = command.fixed_correlation_values_;
    options.no_correlation_constraint_ = command.no_correlation_constraint_;
    options.fixed_variance_ = command.solver_.fixed_variance_;
    options.force_converge_ = command.solver_.force_converge_;
    options.no_converge_ = command.solver_.no_converge_;
    options.allow_constrained_run_ = command.solver_.allow_constrained_run_;
    options.cross_validation_ = command.solver_.cross_validation_;
    options.output_prefix_ = command.runtime_.out_;
    try {
        bivariate_reml_workflow::run(options);
    } catch (const std::exception& error) {
        LOGGER.e(0, error.what());
    }
}

} // namespace

int cli::run_next_reml(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "reml") {
        LOGGER.m(0, "Error: reml requires a command: "
                    "gcta64 reml univariate [options] | gcta64 reml bivariate "
                    "[trait1 trait2] [options]");
        return 2;
    }
    const cli::RemlParseResult parsed = cli::parse_reml_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }

    // Help and usage errors returned above; from here on the run behaves like
    // the legacy dispatch with the log beside the output prefix.
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_reml_command(parsed.command_);
    return 0;
}

void run_reml_command(const cli::RemlCommand& command) {
    // The typed command maps straight onto the workflow options; no legacy
    // argv, no legacy options detour, and fields without a new-CLI option
    // keep the workflow defaults.
    if (command.action_ == cli::RemlAction::Bivariate) {
        run_bivariate_reml_command(command);
        return;
    }
    // The univariate mapping runs univariate_reml_workflow directly
    // (association_only_ stays false because the MLMA triggers are not part
    // of the new command).
    univariate_reml_workflow::Options options;
    options.grm_file_ = command.grm_.grm_file_;
    options.multi_grm_ = command.grm_.multi_grm_;
    options.input_binary_ = command.grm_.input_binary_;
    options.phenotype_file_ = command.pheno_.phenotype_file_;
    options.selected_trait_ = command.pheno_.selected_trait_;
    options.quantitative_covariate_file_ = command.pheno_.quantitative_covariate_file_;
    options.covariate_file_ = command.pheno_.covariate_file_;
    options.quantitative_environment_file_ = command.quantitative_environment_file_;
    options.environment_file_ = command.environment_file_;
    options.keep_file_ = command.grm_.keep_file_;
    options.remove_file_ = command.grm_.remove_file_;
    options.sex_file_ = command.grm_.sex_file_;
    options.weight_file_ = command.weight_file_;
    options.cutoff_ = command.grm_.cutoff_;
    options.adjustment_factor_ = command.grm_.adjustment_factor_;
    options.dosage_compensation_ = command.grm_.dosage_compensation_;
    options.predict_random_effects_ = command.solver_.predict_random_effects_;
    options.estimate_fixed_effects_ = command.solver_.estimate_fixed_effects_;
    options.estimate_fixed_effect_variance_ = command.solver_.estimate_fixed_effect_variance_;
    options.reml_method_ = command.solver_.algorithm_;
    options.max_iterations_ = command.solver_.max_iterations_;
    options.inversion_.method_ = command.solver_.inversion_method_;
    options.inversion_.diagonal_adjustment_ = command.solver_.diagonal_adjustment_;
    options.inversion_.diagonal_multiplier_ = command.solver_.diagonal_multiplier_;
    options.inversion_.execution_context_ = reml_execution_context(command.solver_);
    options.prior_proportions_ = command.solver_.prior_proportions_;
    options.prior_variances_ = command.solver_.prior_variances_;
    options.reduced_component_drop_ = command.solver_.reduced_component_drop_;
    options.no_likelihood_ratio_test_ = command.solver_.no_likelihood_ratio_test_;
    options.prevalence_ = command.prevalence_;
    options.no_constraint_ = command.solver_.no_constraint_;
    options.within_family_ = command.solver_.within_family_;
    options.bending_ = command.solver_.bending_;
    options.unit_diagonal_ = command.solver_.unit_diagonal_;
    options.fixed_variance_ = command.solver_.fixed_variance_;
    options.force_converge_ = command.solver_.force_converge_;
    options.no_converge_ = command.solver_.no_converge_;
    options.allow_constrained_run_ = command.solver_.allow_constrained_run_;
    options.cross_validation_ = command.solver_.cross_validation_;
    options.output_prefix_ = command.runtime_.out_;
    try {
        univariate_reml_workflow::run(options);
    } catch (const std::exception& error) {
        LOGGER.e(0, error.what());
    }
}

int cli::run_next_he(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "he") {
        LOGGER.m(0, "Error: he requires a command: "
                    "gcta64 he univariate [options] | gcta64 he bivariate "
                    "[trait1 trait2] [options]");
        return 2;
    }
    const cli::HeParseResult parsed = cli::parse_he_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }

    // Help and usage errors returned above; from here on the run behaves like
    // the legacy dispatch with the log beside the output prefix.
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_he_command(parsed.command_);
    return 0;
}

void run_he_command(const cli::HeCommand& command) {
    // The typed command maps straight onto the he_analysis options; no legacy
    // argv, no legacy options detour. The mapping mirrors the legacy
    // --HEreg/--HEreg-bivar dispatch field for field: the HE regressions read
    // their binary GRM streams themselves, keep/remove are the only sample
    // filters, and the univariate action analyses trait 1.
    he_analysis::Options options;
    options.grm_file_ = command.grm_.grm_file_;
    options.multi_grm_ = command.grm_.multi_grm_;
    options.phenotype_file_ = command.pheno_.phenotype_file_;
    options.keep_file_ = command.grm_.keep_file_;
    options.remove_file_ = command.grm_.remove_file_;
    options.selected_trait_ = command.pheno_.selected_trait_;
    options.second_trait_ = command.second_trait_;
    options.output_prefix_ = command.runtime_.out_;
    if (command.action_ == cli::HeAction::Bivariate) he_analysis::run_bivariate(options);
    else he_analysis::run_univariate(options);
}

int cli::run_next_blup_snp(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "blup-snp") {
        LOGGER.m(0, "Error: blup-snp requires gcta64 blup-snp <indi-blup-file> [options]");
        return 2;
    }
    const cli::BlupSnpParseResult parsed = cli::parse_blup_snp_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_blup_snp_command(parsed.command_);
    return 0;
}

void run_blup_snp_command(const cli::BlupSnpCommand& command) {
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    apply_next_regions(command.region_, loader);
    loader.blup_indi_file_ = command.indi_blup_file_;

    GenotypeData genotype_data(loader.autosome_num_, loader.rm_high_ld_cutoff_, loader.out_);
    read_next_genotypes(command.dosage_, loader, genotype_data);

    SNPBLUPWorkflow::Options options;
    options.operation_ = command.dosage_.dose_file_.empty() ? SNPBLUPWorkflow::Operation::HardCalls
                                                            : SNPBLUPWorkflow::Operation::Dosage;
    SNPBLUPWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}
