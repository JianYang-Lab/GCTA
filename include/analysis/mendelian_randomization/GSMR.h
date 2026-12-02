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
    static int registerOption(std::map<std::string, std::vector<std::string>>& options_in);
    static void processMain();
};
