#ifndef LD_REGION_H
#define LD_REGION_H

#include "analysis/LDScore.h"

#include <fstream>
#include <string>
#include <vector>

namespace LDRegion {
    struct Partitions {
        std::vector<int> primary;
        std::vector<int> secondary;
    };

    struct Score {
        int count;
        std::vector<std::string> snpNames;
        std::vector<int> chromosomes;
        std::vector<int> positions;
        std::vector<double> mu;
        std::vector<float> meanRsq;
        std::vector<float> snpNum;
        std::vector<float> maxRsq;
        std::vector<float> ldscore;
    };

    // Preserves the legacy two-pass reader: the count comes from nonempty
    // lines in the first pass, so whitespace-only lines enlarge the result
    // while the token-based second pass leaves their entries defaulted. The
    // stream is closed and reopened by name without a second open check.
    Score readScore(std::ifstream &input, const std::string &filename);

    Partitions partition(const LDScore::Input &input, int segmentBp, int windowSnp = 0);
    void write(const LDScore::Input &input, int segmentBp, bool dominance,
               const std::vector<std::string> &snpNames, const std::vector<double> &mu,
               const std::vector<float> &meanRsq, const std::vector<float> &snpNum,
               const std::vector<float> &maxRsq, const std::vector<float> &ldscore,
               const std::string &outputPrefix);
}

#endif
