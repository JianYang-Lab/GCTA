#include "data/individual/SnpFilter.h"

#include <algorithm>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

namespace snp_filter {
Result filter_maf_min(const std::map<std::string, int>& snp_name_map,
                      const std::vector<double>& mu, double maf) {
    Result result;
    for (const auto& item : snp_name_map) {
        const double allele_freq = mu[item.second] * 0.5;
        if (allele_freq <= maf || (1.0 - allele_freq) <= maf) continue;
        result.snp_name_map_.insert(item);
        result.include_.push_back(item.second);
    }
    std::stable_sort(result.include_.begin(), result.include_.end());
    return result;
}

Result filter_maf_max(const std::map<std::string, int>& snp_name_map,
                      const std::vector<double>& mu, double max_maf) {
    Result result;
    for (const auto& item : snp_name_map) {
        const double allele_freq = mu[item.second] * 0.5;
        if (allele_freq > max_maf && 1.0 - allele_freq > max_maf) continue;
        result.snp_name_map_.insert(item);
        result.include_.push_back(item.second);
    }
    std::stable_sort(result.include_.begin(), result.include_.end());
    return result;
}

std::vector<std::string> names_in_region(
    const std::vector<int>& include, const std::vector<int>& chr,
    const std::vector<int>& bp, const std::vector<std::string>& snp_name,
    int chr_target, int bp_target, int wind_size) {
    std::vector<std::string> names;
    for (const int index : include) {
        if (chr[index] == chr_target && std::abs(bp[index] - bp_target) <= wind_size) {
            names.push_back(snp_name[index]);
        }
    }
    return names;
}

Result filter_chr_range(const std::map<std::string, int>& snp_name_map,
                        const std::vector<int>& chr, int chr_start, int chr_end) {
    Result result;
    for (const auto& item : snp_name_map) {
        if (chr[item.second] >= chr_start && chr[item.second] <= chr_end) {
            result.snp_name_map_.insert(item);
            result.include_.push_back(item.second);
        }
    }
    std::stable_sort(result.include_.begin(), result.include_.end());
    return result;
}

std::vector<std::string> filter_target_list(
    const std::map<std::string, int>& all_snp_name_map,
    std::map<std::string, int>& snp_name_map,
    const std::vector<std::string>& requested) {
    std::vector<std::string> retained = requested;
    for (int i = static_cast<int>(retained.size()) - 1; i >= 0; i--) {
        const auto iter = all_snp_name_map.find(retained[i]);
        if (iter != all_snp_name_map.end()) snp_name_map.insert(*iter);
        else retained.erase(retained.begin() + i);
    }
    return retained;
}
} // namespace snp_filter
