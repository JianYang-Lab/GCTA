#ifndef MLMA_WORKFLOW_H
#define MLMA_WORKFLOW_H

#include "analysis/REMLInversion.h"

#include "data/GenotypeData.h"

#include <string>
#include <vector>

// Terminal driver for the ordinary and leave-one-chromosome-out MLM
// association analyses. It takes over the genotype data base slice so the
// genotype, marker and GRM readers operate on the same legacy state.
class MLMAWorkflow : public GenotypeData {
  public:
    struct Options {
        std::string grmFile;
        bool multiGrm = false;
        std::string subtractGrmFile;
        bool inputBinary = true;
        std::string phenotypeFile;
        std::string quantitativeCovariateFile;
        std::string covariateFile;
        int selectedTrait = 1;
        int maxIterations = 100;
        std::vector<double> priorProportions;
        std::vector<double> priorVariances;
        bool noConstraint = false;
        bool withinFamily = false;
        bool inbred = false;
        bool noAdjustCovariates = false;
        int remlMethod = 0;
        REMLInversion::Policy inversion;
        bool fixedVariance = false;
        bool forceConverge = false;
        bool noConverge = false;
        bool allowConstrainedRun = false;
    };

    MLMAWorkflow(GenotypeData&& data, Options options);

    void run();
    void runLoco();

  private:
    Options _options;
};

#endif
