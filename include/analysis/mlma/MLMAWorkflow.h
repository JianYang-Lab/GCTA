#pragma once

#include "analysis/reml/REMLInversion.h"

#include "data/individual/GenotypeData.h"

#include "linalg/ExecutionContext.hpp"

#include <string>
#include <vector>

// Terminal driver for the ordinary and leave-one-chromosome-out MLM
// association analyses. It takes over the genotype data base slice so the
// genotype, marker and GRM readers operate on the same legacy state.
class MLMAWorkflow : public GenotypeData {
  public:
    struct Options {
        std::string grm_file_;
        bool multi_grm_ = false;
        std::string subtract_grm_file_;
        bool input_binary_ = true;
        std::string phenotype_file_;
        std::string quantitative_covariate_file_;
        std::string covariate_file_;
        int selected_trait_ = 1;
        int max_iterations_ = 100;
        std::vector<double> prior_proportions_;
        std::vector<double> prior_variances_;
        bool no_constraint_ = false;
        bool within_family_ = false;
        bool inbred_ = false;
        bool no_adjust_covariates_ = false;
        int reml_method_ = 0;
        reml_inversion::Policy inversion_;
        bool fixed_variance_ = false;
        bool force_converge_ = false;
        bool no_converge_ = false;
        bool allow_constrained_run_ = false;
        gcta_linalg::ExecutionContext association_context_;
    };

    MLMAWorkflow(GenotypeData&& data, Options options);

    void run();
    void run_loco();

  private:
    Options options_;
};
