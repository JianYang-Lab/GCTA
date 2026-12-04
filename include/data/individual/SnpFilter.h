#pragma once

#include <map>
#include <string>
#include <vector>

namespace snp_filter {
struct Result {
    std::map<std::string, int> snp_name_map_;
    std::vector<int> include_;
};

// Removes SNPs with mu/2 <= maf on either tail; the include list is
// stable-sorted by raw index, matching the legacy filter.
Result filter_maf_min(const std::map<std::string, int>& snp_name_map,
                      const std::vector<double>& mu, double maf);
// Removes SNPs with mu/2 > maxMaf on both tails; values exactly at
// maxMaf are kept.
Result filter_maf_max(const std::map<std::string, int>& snp_name_map,
                      const std::vector<double>& mu, double max_maf);

// Names of SNPs on chrTarget within windSize of bpTarget, in include order.
std::vector<std::string> names_in_region(
    const std::vector<int>& include, const std::vector<int>& chr,
    const std::vector<int>& bp, const std::vector<std::string>& snp_name,
    int chr_target, int bp_target, int wind_size);
// Keeps SNPs whose chromosome is within [chrStart, chrEnd].
Result filter_chr_range(const std::map<std::string, int>& snp_name_map,
                        const std::vector<int>& chr, int chr_start, int chr_end);

// Intersects a full SNP-name-to-index map (built from all SNPs) with the
// requested target list, returning the retained target names. The output
// map receives matched entries; unmatched requested names are dropped in
// reverse order, matching the legacy LD target reader.
std::vector<std::string> filter_target_list(
    const std::map<std::string, int>& all_snp_name_map,
    std::map<std::string, int>& snp_name_map,
    const std::vector<std::string>& requested);
} // namespace snp_filter
