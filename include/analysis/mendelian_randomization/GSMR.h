#pragma once

#include "analysis/mendelian_randomization/MRAnalysis.h"

#include <map>
#include <string>
#include <utility>
#include <vector>

class GSMR : public MRAnalysis {
  public:
    explicit GSMR(std::string out) : MRAnalysis(std::move(out)) {
    }
};

void run_gsmr_analysis(const MROptions& options);
