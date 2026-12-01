#ifndef BIVARIATE_REML_WORKFLOW_H
#define BIVARIATE_REML_WORKFLOW_H

#include "analysis/REMLInversion.h"

#include <string>
#include <vector>

namespace BivariateREMLWorkflow {
    // Traits are 1-based positions in the phenotype file, as in REMLInput.
    // cutoff, adjustmentFactor and dosageCompensation keep the legacy -2
    // sentinels, so a value above -1 enables the corresponding GRM step.
    struct Options {
        std::string grmFile;
        bool multiGrm = false;
        bool inputBinary = true;
        std::string phenotypeFile;
        int selectedTrait = 1;
        int secondTrait = 2;
        std::string quantitativeCovariateFile;
        std::string covariateFile;
        std::string keepFile;
        std::string removeFile;
        std::string sexFile;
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
        double prevalence = -2.0;
        double secondPrevalence = -2.0;
        bool noConstraint = false;
        bool ignoreResidualCovariance = false;
        std::vector<double> fixedCorrelationValues;
        bool noCorrelationConstraint = false;
        bool fixedVariance = false;
        bool forceConverge = false;
        bool noConverge = false;
        bool allowConstrainedRun = false;
        bool crossValidation = false;
        std::string outputPrefix;
    };

    // The likelihood-ratio test is always off, as the legacy entry point forced
    // it before staging the components.
    void run(const Options &options);
}

#endif
