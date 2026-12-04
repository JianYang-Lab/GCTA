#pragma once

#include "analysis/ld/LDScore.h"

#include <string>
#include <vector>

namespace ld_max {
struct Partitions {
    std::vector<int> primary_;
    std::vector<int> secondary_;
    std::vector<int> limits_;
};

Partitions partition(const ld_score::Input& input, int window_bp, int window_snp);

template <typename Scalar>
void accumulate(const ld_score::Input& input, const std::vector<int>& points,
                ld_score::Vector<Scalar>& multi_rsq, ld_score::Vector<Scalar>& multi_rsq_adj,
                ld_score::Vector<Scalar>& max_rsq, std::vector<int>& max_pos,
                double rsq_cutoff, bool dominance);

template <typename Scalar>
void write(const ld_score::Input& input, int window_size, double rsq_cutoff, bool dominance,
           const std::vector<std::string>& snp_names, const std::vector<double>& mu,
           const std::string& output_prefix);

extern template void accumulate<float>(const ld_score::Input&, const std::vector<int>&,
                                       ld_score::Vector<float>&, ld_score::Vector<float>&, ld_score::Vector<float>&,
                                       std::vector<int>&, double, bool);
extern template void accumulate<double>(const ld_score::Input&, const std::vector<int>&,
                                        ld_score::Vector<double>&, ld_score::Vector<double>&, ld_score::Vector<double>&,
                                        std::vector<int>&, double, bool);
extern template void write<float>(const ld_score::Input&, int, double, bool,
                                  const std::vector<std::string>&, const std::vector<double>&, const std::string&);
extern template void write<double>(const ld_score::Input&, int, double, bool,
                                   const std::vector<std::string>&, const std::vector<double>&, const std::string&);
} // namespace ld_max
