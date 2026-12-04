#pragma once

#include "analysis/ld/LDScore.h"

#include <string>
#include <vector>

namespace ld_multi_score {
struct Membership {
    std::vector<std::vector<bool>> set_flags_;
    std::vector<int> match_counts_;
};

Membership membership(const std::vector<std::string>& snp_names, const std::vector<int>& include,
                      const std::vector<std::vector<std::string>>& set_names);

template <typename Scalar>
void accumulate(const ld_score::Input& input, const std::vector<int>& points,
                const std::vector<int>& limits,
                const std::vector<std::vector<bool>>& set_flags,
                std::vector<ld_score::Vector<Scalar>>& mean_rsq,
                std::vector<ld_score::Vector<Scalar>>& snp_num,
                std::vector<ld_score::Vector<Scalar>>& max_rsq, bool second,
                double rsq_cutoff, bool dominance);

template <typename Scalar>
void write(const ld_score::Input& input, int window_size, double rsq_cutoff, bool dominance,
           const std::vector<std::vector<bool>>& set_flags,
           const std::vector<std::string>& snp_names, const std::vector<double>& mu,
           const std::string& output_prefix);

extern template void accumulate<float>(const ld_score::Input&, const std::vector<int>&,
                                       const std::vector<int>&, const std::vector<std::vector<bool>>&,
                                       std::vector<ld_score::Vector<float>>&, std::vector<ld_score::Vector<float>>&,
                                       std::vector<ld_score::Vector<float>>&, bool, double, bool);
extern template void accumulate<double>(const ld_score::Input&, const std::vector<int>&,
                                        const std::vector<int>&, const std::vector<std::vector<bool>>&,
                                        std::vector<ld_score::Vector<double>>&, std::vector<ld_score::Vector<double>>&,
                                        std::vector<ld_score::Vector<double>>&, bool, double, bool);
extern template void write<float>(const ld_score::Input&, int, double, bool,
                                  const std::vector<std::vector<bool>>&, const std::vector<std::string>&,
                                  const std::vector<double>&, const std::string&);
extern template void write<double>(const ld_score::Input&, int, double, bool,
                                   const std::vector<std::vector<bool>>&, const std::vector<std::string>&,
                                   const std::vector<double>&, const std::string&);
} // namespace ld_multi_score
