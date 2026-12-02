#ifndef GRM_CONSTRUCTION_WORKFLOW_H
#define GRM_CONSTRUCTION_WORKFLOW_H

#include "data/GenotypeData.h"

#include <string>

// Terminal driver for building a GRM from the loaded genotype data. It takes
// over the genotype data base slice so the recoding, standardization and the
// builder operate on the same legacy marker and sample state.
class GRMConstructionWorkflow : public GenotypeData {
  public:
    struct Options {
        bool dominance = false;
        bool xchr = false;
        bool inbred = false;
        bool outputBinary = true;
        int method = 0;
        bool associationOnly = false;
        bool diagonalF3 = false;
        std::string subpopulationFile;
    };

    GRMConstructionWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    Options _options;
};

#endif
