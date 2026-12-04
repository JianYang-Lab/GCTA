#pragma once

#include "data/individual/GenotypeData.h"

#include <string>

// Terminal driver for the population-genetics analyses: proportion of
// ancestral alleles, inbreeding coefficients and Fst. It takes over the
// genotype data base slice so the genotype readers operate on the same legacy
// marker and sample state.
class PopulationWorkflow : public GenotypeData {
  public:
    enum class Operation {
        Paa,
        Ibc,
        Fst,
    };

    struct Options {
        Operation operation_ = Operation::Paa;
        std::string ancestral_allele_file_;
        bool include_all_ = false;
        std::string subpopulation_file_;
    };

    PopulationWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void run_paa();
    void run_ibc();
    void run_fst();

    Options options_;
};
