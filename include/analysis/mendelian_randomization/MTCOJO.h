#pragma once

#include "analysis/mendelian_randomization/MRAnalysis.h"

#include <map>
#include <string>
#include <utility>
#include <vector>

class MTCOJO : public MRAnalysis {
  public:
    explicit MTCOJO(std::string out) : MRAnalysis(std::move(out)) {
    }
};

void run_mtcojo_analysis(const MROptions& options);
