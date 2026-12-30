#pragma once

#include <string>
#include <vector>

namespace CLI {
class App;
}

namespace cli {

// GRM input slice shared by the REML families: a single GRM prefix or a
// multi-GRM list (exactly one), the binary/gz format of the GRM files, the
// shared GRM manipulation steps (relatedness pruning, sampling-error
// adjustment, dosage compensation with its required sex file) and the sample
// filters the workflows apply before aligning the phenotype. The sentinels
// keep the workflow defaults: cutoff_, adjustment_factor_ and
// dosage_compensation_ at -2 mean "not requested".
struct GrmInputOptions {
    std::string grm_file_; // the --grm prefix, or the --mgrm list when multi_grm_
    bool multi_grm_ = false;
    bool input_binary_ = true;
    double cutoff_ = -2.0;
    double adjustment_factor_ = -2.0;
    int dosage_compensation_ = -2;
    std::string sex_file_;
    std::string keep_file_;
    std::string remove_file_;
};

// Phenotype and covariate slice shared by the REML families. The phenotype
// file is required on every REML command; selected_trait_ is the 1-based
// column inside it, given through --mpheno on the univariate command and
// through the positional trait pair on the bivariate command.
struct PhenoCovarOptions {
    std::string phenotype_file_;
    int selected_trait_ = 1;
    std::string quantitative_covariate_file_;
    std::string covariate_file_;
};

// Solver slice of the REML families, mirroring the fields the legacy
// --reml-* modifiers set in univariate_reml_workflow::Options and
// bivariate_reml_workflow::Options. no_likelihood_ratio_test_ holds the
// effective value the univariate command resolves (an explicit component
// list re-enables the test that the multi-GRM default turns off); the
// bivariate workflow always runs without the test and has no matching
// fields. reduced_component_drop_ keeps the legacy {1} default the reduced
// model drops when the test runs without an explicit list. The bending and
// unit-diagonal fields exist only in the univariate workflow; the
// within-family field is also used by MLMA.
struct RemlSolverOptions {
    int algorithm_ = 0; // 0 AI-REML, 1 Fisher-scoring, 2 EM
    int max_iterations_ = 100;
    std::vector<double> prior_proportions_;
    std::vector<double> prior_variances_; // --priors-var, or --fixed-var values
    bool fixed_variance_ = false;
    bool no_constraint_ = false;
    int inversion_method_ = 0;
    int diagonal_adjustment_ = 0;
    double diagonal_multiplier_ = 0.01;
    bool no_likelihood_ratio_test_ = false;
    std::vector<int> reduced_component_drop_ = {1};
    bool force_converge_ = false;
    bool no_converge_ = false;
    bool allow_constrained_run_ = false;
    bool bending_ = false;
    bool unit_diagonal_ = false;
    bool predict_random_effects_ = false;
    bool estimate_fixed_effects_ = false;
    bool estimate_fixed_effect_variance_ = false;
    bool cross_validation_ = false;
    bool within_family_ = false;
    std::string device_ = "cpu"; // --device cpu|cuda
    int gpu_id_ = 0;             // --gpu-id <index>
};

// CLI11 registration helpers for the slices above; they bind the same flags,
// validators and defaults for every REML command. The headers only forward
// declare CLI::App so callers never include CLI11. The command parser owns
// the cross-option rules (for example the multi-GRM default of the
// likelihood-ratio test), so the helpers stay pure registration.
//
// require_grm selects the GRM file rule of the group: the required pair
// (exactly one of --grm/--mgrm) or the optional pair (none or exactly one)
// that the univariate REML command uses to fit the null model, as the legacy
// --reml without a GRM did. The manipulation options follow the group either
// way; the command parser rejects them when no GRM input is given.
void add_grm_input_options(CLI::App& app, GrmInputOptions& options, std::string& input_format,
                           bool require_grm = true);
void add_pheno_option(CLI::App& app, PhenoCovarOptions& options);
void add_mpheno_option(CLI::App& app, PhenoCovarOptions& options);
void add_covariate_options(CLI::App& app, PhenoCovarOptions& options);
void add_pheno_covar_options(CLI::App& app, PhenoCovarOptions& options);

// The GRM input rule and the sample filters, split out of
// add_grm_input_options for the HE family, whose commands accept the shared
// spellings without the manipulation options (the HE regressions read binary
// GRM streams only and no REML solver fields). add_grm_input_options composes
// them with the manipulation options in the same order as before the
// extraction, so the REML registration order and help output stay unchanged.
void add_grm_file_options(CLI::App& app, GrmInputOptions& options);
void add_sample_filter_options(CLI::App& app, GrmInputOptions& options);

// The same GRM input rule with the GRM itself optional: none or exactly one
// of --grm/--mgrm, split out for the MLMA commands, whose workflow constructs
// the GRM from the PLINK genotypes when neither spelling is given, and for
// the univariate REML command, whose workflow fits the null model. The
// multi_grm_ resolution and the empty grm_file_ stay with the command parser.
void add_optional_grm_file_options(CLI::App& app, GrmInputOptions& options);

// The trait column, split out of add_pheno_covar_options for the HE
// univariate command, whose trait selection is --mpheno exactly as in the
// REML univariate command; the HE bivariate command rejects it because its
// trait pair is the positional argument. add_pheno_covar_options keeps the
// registration order unchanged.
void add_mpheno_option(CLI::App& app, PhenoCovarOptions& options);

// Registration scope of the solver slice: both commands accept the shared
// algorithm/inversion/convergence/output flags in the same order, and the
// univariate command alone adds the likelihood-ratio pair, the pre-iteration
// bending/diag-one pair and the within-family model, which have no bivariate
// workflow fields. lrt_drop is only bound under the Univariate scope. The
// Mlma scope registers the solver fields the MLMA workflow reads
// (algorithm/iterations/priors/fixed variance/constraint/inversion policy/
// convergence handling plus --within-family); the likelihood-ratio pair, the
// pre-iteration pair and the output-trigger flags are not MLMA workflow
// fields and stay unregistered, exactly like the legacy MLMA dispatch.
enum class RemlSolverScope {
    Univariate,
    Bivariate,
    Mlma,
};
void add_reml_solver_options(CLI::App& app, RemlSolverOptions& options, std::vector<int>& lrt_drop,
                             RemlSolverScope scope = RemlSolverScope::Univariate);

} // namespace cli
