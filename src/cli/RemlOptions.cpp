// Shared typed option slices for the new REML commands and their CLI11
// registration helpers. Pure registration: no logger, no thread state, no
// data files.

#include "cli/RemlOptions.h"

#include <CLI/CLI.hpp>

namespace cli {

void add_grm_file_options(CLI::App& app, GrmInputOptions& options) {
    // The group fills grm_file_ with whichever spelling was given; exactly
    // one of the two is accepted and multi_grm_ is resolved by the command
    // parser from the option counts.
    auto* input = app.add_option_group("grm input", "exactly one of --grm or --mgrm");
    input->add_option("--grm", options.grm_file_, "GRM file prefix");
    input->add_option("--mgrm", options.grm_file_, "File of GRM file prefixes to analyse jointly");
    input->require_option(1);
}

void add_optional_grm_file_options(CLI::App& app, GrmInputOptions& options) {
    // The MLMA variant of the GRM input rule: none or exactly one of the two
    // spellings. Without either, the workflow constructs the GRM from the
    // PLINK genotypes, so grm_file_ stays empty and multi_grm_ stays false.
    auto* input = app.add_option_group("grm input", "at most one of --grm or --mgrm");
    input->add_option("--grm", options.grm_file_, "GRM file prefix");
    input->add_option("--mgrm", options.grm_file_, "File of GRM file prefixes to analyse jointly");
    input->require_option(0, 1);
}

void add_sample_filter_options(CLI::App& app, GrmInputOptions& options) {
    app.add_option("--keep", options.keep_file_, "File of individuals to keep")
        ->check(CLI::ExistingFile);
    app.add_option("--remove", options.remove_file_, "File of individuals to remove")
        ->check(CLI::ExistingFile);
}

void add_grm_input_options(CLI::App& app, GrmInputOptions& options, std::string& input_format,
                           bool require_grm) {
    if (require_grm) add_grm_file_options(app, options);
    else add_optional_grm_file_options(app, options);

    app.add_option("--input-format", input_format, "GRM file format: binary or gz")
        ->check(CLI::IsMember({"binary", "gz"}));
    app.add_option("--grm-cutoff", options.cutoff_,
                   "Remove individuals with a relatedness above this cutoff")
        ->check(CLI::Range(0.0, 2.0));
    app.add_option("--grm-adj", options.adjustment_factor_,
                   "Adjust the GRM diagonal for sampling errors")
        ->check(CLI::Range(0.0, 1.0));
    app.add_option("--dc", options.dosage_compensation_,
                   "Dosage compensation level: 0 none, 1 full (needs --update-sex)")
        ->check(CLI::IsMember({0, 1}));
    app.add_option("--update-sex", options.sex_file_, "File of individual sexes to update")
        ->check(CLI::ExistingFile);
    add_sample_filter_options(app, options);
}

void add_pheno_option(CLI::App& app, PhenoCovarOptions& options) {
    app.add_option("--pheno", options.phenotype_file_, "Phenotype file")->required()->check(CLI::ExistingFile);
}

void add_covariate_options(CLI::App& app, PhenoCovarOptions& options) {
    app.add_option("--qcovar", options.quantitative_covariate_file_,
                   "File of quantitative covariates")
        ->check(CLI::ExistingFile);
    app.add_option("--covar", options.covariate_file_, "File of discrete covariates")
        ->check(CLI::ExistingFile);
}

void add_mpheno_option(CLI::App& app, PhenoCovarOptions& options) {
    app.add_option("--mpheno", options.selected_trait_, "Phenotype column to analyse (1-based)");
}

void add_pheno_covar_options(CLI::App& app, PhenoCovarOptions& options) {
    add_pheno_option(app, options);
    add_mpheno_option(app, options);
    add_covariate_options(app, options);
}

void add_reml_solver_options(CLI::App& app, RemlSolverOptions& options, std::vector<int>& lrt_drop,
                             RemlSolverScope scope) {
    app.add_option("--algorithm", options.algorithm_,
                   "REML algorithm: 0 AI-REML, 1 Fisher-scoring, 2 EM")
        ->check(CLI::IsMember({0, 1, 2}));
    app.add_option("--maxit", options.max_iterations_, "Maximum number of iterations")
        ->check(CLI::Range(1, 10000));
    app.add_option("--priors", options.prior_proportions_,
                   "Initial values of the variance-explained proportions");
    app.add_option("--priors-var", options.prior_variances_,
                   "Initial values of the variance components");
    app.add_option("--fixed-var", options.prior_variances_,
                   "Fix the variance components at these values");
    app.add_flag("--no-constrain", options.no_constraint_,
                 "Drop the non-negative constraint on the variance components");
    app.add_option("--inversion", options.inversion_method_,
                   "V inversion method: 0 default (LLT), 1 LLT, 2 LU, 3 QR, 4 fallback QR, 5 SVD")
        ->check(CLI::IsMember({0, 1, 2, 3, 4, 5}));
    app.add_option("--diag-adj", options.diagonal_adjustment_,
                   "Diagonal adjustment when V is not invertible: 0 none, 1 add a small diagonal value, 2 bending")
        ->check(CLI::IsMember({0, 1, 2}));
    app.add_option("--diag-mul", options.diagonal_multiplier_,
                   "Factor of the diagonal adjustment or bending");
    if (scope == RemlSolverScope::Univariate) {
        app.add_flag("--no-lrt", options.no_likelihood_ratio_test_,
                     "Skip the likelihood-ratio test of the variance components");
        app.add_option("--lrt", lrt_drop,
                       "Components the reduced likelihood-ratio model drops (1-based)");
    }
    app.add_flag("--force-converge", options.force_converge_,
                 "Keep the estimates when the information matrix is not invertible");
    app.add_flag("--allow-no-converge", options.no_converge_,
                 "Report the estimates instead of aborting when the likelihood does not converge");
    app.add_flag("--amzvc", options.allow_constrained_run_,
                 "Fall back to the constrained run when the unconstrained fit fails");
    if (scope == RemlSolverScope::Univariate) {
        app.add_flag("--bending", options.bending_, "Bend the variance components before the iteration");
        app.add_flag("--diag-one", options.unit_diagonal_,
                     "Normalize every GRM to a unit diagonal before the fit");
    }
    if (scope != RemlSolverScope::Mlma) {
        app.add_flag("--pred-rand", options.predict_random_effects_,
                     "Write the individual random-effect estimates (.indi.blp)");
        app.add_flag("--est-fix", options.estimate_fixed_effects_,
                     "Estimate and report the fixed effects");
        app.add_flag("--est-fix-varcov", options.estimate_fixed_effect_variance_,
                     "Estimate the fixed effects and their covariance matrix (implies --est-fix)");
        app.add_flag("--cvblup", options.cross_validation_,
                     "Write the cross-validated BLUPs (.indi.cvblp)");
        app.add_option("--device", options.device_, "Compute device for dense REML inversion: cpu or cuda")
            ->check(CLI::IsMember({"cpu", "cuda"}));
        app.add_option("--gpu-id", options.gpu_id_, "CUDA device index (used with --device cuda)")
            ->check(CLI::NonNegativeNumber);
    }
    if (scope != RemlSolverScope::Bivariate) {
        app.add_flag("--within-family", options.within_family_, "Fit the within-family model");
    }
}

} // namespace cli
