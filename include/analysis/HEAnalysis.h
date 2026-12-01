#ifndef HE_ANALYSIS_H
#define HE_ANALYSIS_H

#include <string>

namespace HEAnalysis {
    // Traits are 1-based positions in the phenotype file, as in REMLInput.
    struct Options {
        std::string grmFile;
        bool multiGrm = false;
        std::string phenotypeFile;
        std::string keepFile;
        std::string removeFile;
        int selectedTrait = 1;
        int secondTrait = 2;
        std::string outputPrefix;
    };

    void runUnivariate(const Options &options);
    void runBivariate(const Options &options);
}

#endif
