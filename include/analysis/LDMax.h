#ifndef LD_MAX_H
#define LD_MAX_H

#include "analysis/LDScore.h"

#include <string>
#include <vector>

namespace LDMax {
struct Partitions {
    std::vector<int> primary;
    std::vector<int> secondary;
    std::vector<int> limits;
};

Partitions partition(const LDScore::Input& input, int windowBp, int windowSnp);

template <typename Scalar>
void accumulate(const LDScore::Input& input, const std::vector<int>& points,
                LDScore::Vector<Scalar>& multiRsq, LDScore::Vector<Scalar>& multiRsqAdj,
                LDScore::Vector<Scalar>& maxRsq, std::vector<int>& maxPos,
                double rsqCutoff, bool dominance);

template <typename Scalar>
void write(const LDScore::Input& input, int windowSize, double rsqCutoff, bool dominance,
           const std::vector<std::string>& snpNames, const std::vector<double>& mu,
           const std::string& outputPrefix);

extern template void accumulate<float>(const LDScore::Input&, const std::vector<int>&,
                                       LDScore::Vector<float>&, LDScore::Vector<float>&, LDScore::Vector<float>&,
                                       std::vector<int>&, double, bool);
extern template void accumulate<double>(const LDScore::Input&, const std::vector<int>&,
                                        LDScore::Vector<double>&, LDScore::Vector<double>&, LDScore::Vector<double>&,
                                        std::vector<int>&, double, bool);
extern template void write<float>(const LDScore::Input&, int, double, bool,
                                  const std::vector<std::string>&, const std::vector<double>&, const std::string&);
extern template void write<double>(const LDScore::Input&, int, double, bool,
                                   const std::vector<std::string>&, const std::vector<double>&, const std::string&);
} // namespace LDMax

#endif
