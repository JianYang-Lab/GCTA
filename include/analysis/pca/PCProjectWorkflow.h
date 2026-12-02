#pragma once

#include "individual/GenotypeData.h"

#include <string>

// Terminal driver for the PC loading and projection steps. It takes over the
// genotype data base slice so the marker inclusion and reference allele
// mutations stay on the same legacy marker and sample state.
class PCProjectWorkflow : public GenotypeData {
  public:
    enum class Operation {
        PcLoading,
        Project,
    };

    struct Options {
        Operation operation = Operation::PcLoading;
        std::string pcFile;
        std::string projectFile;
        int projectN = 0;
    };

    PCProjectWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void runPcLoading();
    void runProject();

    Options options_;
};
