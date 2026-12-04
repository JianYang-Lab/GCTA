#pragma once

#include "analysis/ld/LDScore.h"

#include <fstream>
#include <string>
#include <vector>

namespace ld_region {
struct Partitions {
    std::vector<int> primary_;
    std::vector<int> secondary_;
};

struct Score {
    int count_;
    std::vector<std::string> snp_names_;
    std::vector<int> chromosomes_;
    std::vector<int> positions_;
    std::vector<double> mu_;
    std::vector<float> mean_rsq_;
    std::vector<float> snp_num_;
    std::vector<float> max_rsq_;
    std::vector<float> ldscore_;
};

// Preserves the legacy two-pass reader: the count comes from nonempty
// lines in the first pass, so whitespace-only lines enlarge the result
// while the token-based second pass leaves their entries defaulted. The
// stream is closed and reopened by name without a second open check.
Score read_score(std::ifstream& input, const std::string& filename);

Partitions partition(const ld_score::Input& input, int segment_bp, int window_snp = 0);
void write(const ld_score::Input& input, int segment_bp, bool dominance,
           const std::vector<std::string>& snp_names, const std::vector<double>& mu,
           const std::vector<float>& mean_rsq, const std::vector<float>& snp_num,
           const std::vector<float>& max_rsq, const std::vector<float>& ldscore,
           const std::string& output_prefix);
} // namespace ld_region
