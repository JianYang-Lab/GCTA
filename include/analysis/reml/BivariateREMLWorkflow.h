#pragma once

#include "analysis/reml/REMLInversion.h"

#include <string>
#include <vector>

namespace bivariate_reml_workflow {
// Traits are 1-based positions in the phenotype file, as in reml_input.
// cutoff_, adjustment_factor_ and dosage_compensation_ keep the legacy -2
// sentinels, so a value above -1 enables the corresponding GRM step.
struct Options {
    std::string grm_file_;
    bool multi_grm_ = false;
    bool input_binary_ = true;
    std::string phenotype_file_;
    int selected_trait_ = 1;
    int second_trait_ = 2;
    std::string quantitative_covariate_file_;
    std::string covariate_file_;
    std::string keep_file_;
    std::string remove_file_;
    std::string sex_file_;
    double cutoff_ = -2.0;
    double adjustment_factor_ = -2.0;
    int dosage_compensation_ = -2;
    bool predict_random_effects_ = false;
    bool estimate_fixed_effects_ = false;
    bool estimate_fixed_effect_variance_ = false;
    int reml_method_ = 0;
    int max_iterations_ = 100;
    reml_inversion::Policy inversion_;
    std::vector<double> prior_proportions_;
    std::vector<double> prior_variances_;
    double prevalence_ = -2.0;
    double second_prevalence_ = -2.0;
    bool no_constraint_ = false;
    bool ignore_residual_covariance_ = false;
    std::vector<double> fixed_correlation_values_;
    bool no_correlation_constraint_ = false;
    bool fixed_variance_ = false;
    bool force_converge_ = false;
    bool no_converge_ = false;
    bool allow_constrained_run_ = false;
    bool cross_validation_ = false;
    std::string output_prefix_;
};

// The likelihood-ratio test is always off, as the legacy entry point forced
// it before staging the components.
void run(const Options& options);
} // namespace bivariate_reml_workflow
