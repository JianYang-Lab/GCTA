#ifndef POPULATION_WORKFLOW_H
#define POPULATION_WORKFLOW_H

#include "data/GenotypeData.h"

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
        Operation operation = Operation::Paa;
        std::string ancestralAlleleFile;
        bool includeAll = false;
        std::string subpopulationFile;
    };

    PopulationWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void runPaa();
    void runIbc();
    void runFst();

    Options _options;
};

#endif
