#ifndef GWAS_SIMULATION_WORKFLOW_H
#define GWAS_SIMULATION_WORKFLOW_H

#include "data/GenotypeData.h"

#include <string>

// Terminal driver for simulation based on real genotype data. It takes over
// the genotype data base slice so the QTL selection and the genotype recoding
// operate on the same legacy marker and sample state.
class GWASSimulationWorkflow : public GenotypeData {
  public:
    struct Options {
        int replicates = 1;
        std::string qtlFile;
        int caseCount = 0;
        int controlCount = 0;
        double heritability = 0.1;
        double prevalence = 0.1;
        int seed = 0;
        bool outputCausal = false;
        bool emBayesB = false;
        int effectModel = 0;
    };

    GWASSimulationWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    Options _options;
};

#endif
