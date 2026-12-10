#pragma once

#include "data/individual/GenotypeData.h"

#include "linalg/ExecutionContext.hpp"

#include <string>

// Terminal driver for building a GRM from the loaded genotype data. It takes
// over the genotype data base slice so the recoding, standardization and the
// builder operate on the same legacy marker and sample state.
class GRMConstructionWorkflow : public GenotypeData {
  public:
    struct Options {
        bool dominance_ = false;
        bool xchr_ = false;
        bool inbred_ = false;
        bool output_binary_ = true;
        int method_ = 0;
        bool association_only_ = false;
        bool diagonal_f3_ = false;
        std::string subpopulation_file_;
        gcta_linalg::ExecutionContext execution_context_;
    };

    GRMConstructionWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    Options options_;
};
