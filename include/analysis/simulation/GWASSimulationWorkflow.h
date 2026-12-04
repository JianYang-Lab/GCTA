#pragma once

#include "data/individual/GenotypeData.h"

#include <string>

// Terminal driver for simulation based on real genotype data. It takes over
// the genotype data base slice so the QTL selection and the genotype recoding
// operate on the same legacy marker and sample state.
class GWASSimulationWorkflow : public GenotypeData {
  public:
    struct Options {
        int replicates_ = 1;
        std::string qtl_file_;
        int case_count_ = 0;
        int control_count_ = 0;
        double heritability_ = 0.1;
        double prevalence_ = 0.1;
        int seed_ = 0;
        bool output_causal_ = false;
        bool em_bayes_b_ = false;
        int effect_model_ = 0;
    };

    GWASSimulationWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    Options options_;
};
