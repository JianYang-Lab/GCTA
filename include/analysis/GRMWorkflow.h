#ifndef GRM_WORKFLOW_H
#define GRM_WORKFLOW_H

#include <string>

namespace GRMWorkflow {
    enum class Operation {
        Write,
        PruneBigK,
        PCA,
    };

    struct Options {
        Operation operation = Operation::Write;
        std::string grmFile;
        bool multiGrm = false;
        std::string keepFile;
        std::string removeFile;
        std::string sexFile;
        double cutoff = -2.0;
        double adjustmentFactor = -2.0;
        int dosageCompensation = -2;
        bool inputBinary = true;
        bool outputBinary = true;
        double bigKThreshold = -1.0;
        int pcCount = 20;
        std::string outputPrefix;
    };

    void run(const Options &options);
}

#endif
