#ifndef LD_MULTI_SCORE_H
#define LD_MULTI_SCORE_H

#include "analysis/LDScore.h"

#include <string>
#include <vector>

namespace LDMultiScore {
struct Membership {
    std::vector<std::vector<bool>> setFlags;
    std::vector<int> matchCounts;
};

Membership membership(const std::vector<std::string>& snpNames, const std::vector<int>& include,
                      const std::vector<std::vector<std::string>>& setNames);

template <typename Scalar>
void accumulate(const LDScore::Input& input, const std::vector<int>& points,
                const std::vector<int>& limits,
                const std::vector<std::vector<bool>>& setFlags,
                std::vector<LDScore::Vector<Scalar>>& meanRsq,
                std::vector<LDScore::Vector<Scalar>>& snpNum,
                std::vector<LDScore::Vector<Scalar>>& maxRsq, bool second,
                double rsqCutoff, bool dominance);

template <typename Scalar>
void write(const LDScore::Input& input, int windowSize, double rsqCutoff, bool dominance,
           const std::vector<std::vector<bool>>& setFlags,
           const std::vector<std::string>& snpNames, const std::vector<double>& mu,
           const std::string& outputPrefix);

extern template void accumulate<float>(const LDScore::Input&, const std::vector<int>&,
                                       const std::vector<int>&, const std::vector<std::vector<bool>>&,
                                       std::vector<LDScore::Vector<float>>&, std::vector<LDScore::Vector<float>>&,
                                       std::vector<LDScore::Vector<float>>&, bool, double, bool);
extern template void accumulate<double>(const LDScore::Input&, const std::vector<int>&,
                                        const std::vector<int>&, const std::vector<std::vector<bool>>&,
                                        std::vector<LDScore::Vector<double>>&, std::vector<LDScore::Vector<double>>&,
                                        std::vector<LDScore::Vector<double>>&, bool, double, bool);
extern template void write<float>(const LDScore::Input&, int, double, bool,
                                  const std::vector<std::vector<bool>>&, const std::vector<std::string>&,
                                  const std::vector<double>&, const std::string&);
extern template void write<double>(const LDScore::Input&, int, double, bool,
                                   const std::vector<std::vector<bool>>&, const std::vector<std::string>&,
                                   const std::vector<double>&, const std::string&);
} // namespace LDMultiScore

#endif
