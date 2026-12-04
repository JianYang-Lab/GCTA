#pragma once

#include "analysis/reml/REMLInversion.h"

#include <string>
#include <vector>

namespace univariate_reml_workflow {
// Traits are 1-based positions in the phenotype file, as in reml_input.
// cutoff_, adjustment_factor_ and dosage_compensation_ keep the legacy -2
// sentinels, so a value above -1 enables the corresponding GRM step.
struct Options {
    std::string grm_file_;
    bool multi_grm_ = false;
    bool input_binary_ = true;
    std::string phenotype_file_;
    int selected_trait_ = 1;
    std::string quantitative_covariate_file_;
    std::string covariate_file_;
    std::string quantitative_environment_file_;
    std::string environment_file_;
    std::string keep_file_;
    std::string remove_file_;
    std::string sex_file_;
    std::string weight_file_;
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
    std::vector<int> reduced_component_drop_;
    bool no_likelihood_ratio_test_ = false;
    double prevalence_ = -2.0;
    bool no_constraint_ = false;
    bool association_only_ = false;
    bool within_family_ = false;
    bool bending_ = false;
    bool unit_diagonal_ = false;
    bool fixed_variance_ = false;
    bool force_converge_ = false;
    bool no_converge_ = false;
    bool allow_constrained_run_ = false;
    bool cross_validation_ = false;
    std::string output_prefix_;
};

void run(const Options& options);
} // namespace univariate_reml_workflow
