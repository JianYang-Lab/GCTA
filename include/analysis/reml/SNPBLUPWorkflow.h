#pragma once

#include "data/individual/GenotypeData.h"

// Terminal driver for SNP BLUP output from previously loaded individual
// genetic values. It shares the genotype data base slice so hard calls and
// dosages use the same marker and sample state as the legacy path.
class SNPBLUPWorkflow : public GenotypeData {
  public:
    enum class Operation {
        HardCalls,
        Dosage,
    };

    struct Options {
        Operation operation_ = Operation::HardCalls;
    };

    SNPBLUPWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    Options options_;
};
