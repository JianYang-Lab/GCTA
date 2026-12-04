#pragma once

#include "data/individual/GenotypeData.h"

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
        Operation operation_ = Operation::PcLoading;
        std::string pc_file_;
        std::string project_file_;
        int project_n_ = 0;
    };

    PCProjectWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void run_pc_loading();
    void run_project();

    Options options_;
};
