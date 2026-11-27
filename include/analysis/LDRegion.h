#ifndef LD_REGION_H
#define LD_REGION_H

#include "analysis/LDScore.h"

#include <string>
#include <vector>

namespace LDRegion {
    struct Partitions {
        std::vector<int> primary;
        std::vector<int> secondary;
    };

    Partitions partition(const LDScore::Input &input, int segmentBp, int windowSnp = 0);
    void write(const LDScore::Input &input, int segmentBp, bool dominance,
               const std::vector<std::string> &snpNames, const std::vector<double> &mu,
               const std::vector<float> &meanRsq, const std::vector<float> &snpNum,
               const std::vector<float> &maxRsq, const std::vector<float> &ldscore,
               const std::string &outputPrefix);
}

#endif
