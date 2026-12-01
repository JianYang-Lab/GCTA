#ifndef UNIVARIATE_REML_WORKFLOW_H
#define UNIVARIATE_REML_WORKFLOW_H

#include "analysis/REMLInversion.h"

#include <string>
#include <vector>

namespace UnivariateREMLWorkflow {
    // Traits are 1-based positions in the phenotype file, as in REMLInput.
    // cutoff, adjustmentFactor and dosageCompensation keep the legacy -2
    // sentinels, so a value above -1 enables the corresponding GRM step.
    struct Options {
        std::string grmFile;
        bool multiGrm = false;
        bool inputBinary = true;
        std::string phenotypeFile;
        int selectedTrait = 1;
        std::string quantitativeCovariateFile;
        std::string covariateFile;
        std::string quantitativeEnvironmentFile;
        std::string environmentFile;
        std::string keepFile;
        std::string removeFile;
        std::string sexFile;
        std::string weightFile;
        double cutoff = -2.0;
        double adjustmentFactor = -2.0;
        int dosageCompensation = -2;
        bool predictRandomEffects = false;
        bool estimateFixedEffects = false;
        bool estimateFixedEffectVariance = false;
        int remlMethod = 0;
        int maxIterations = 100;
        REMLInversion::Policy inversion;
        std::vector<double> priorProportions;
        std::vector<double> priorVariances;
        std::vector<int> reducedComponentDrop;
        bool noLikelihoodRatioTest = false;
        double prevalence = -2.0;
        bool noConstraint = false;
        bool associationOnly = false;
        bool withinFamily = false;
        bool bending = false;
        bool unitDiagonal = false;
        bool fixedVariance = false;
        bool forceConverge = false;
        bool noConverge = false;
        bool allowConstrainedRun = false;
        bool crossValidation = false;
        std::string outputPrefix;
    };

    void run(const Options &options);
}

#endif
