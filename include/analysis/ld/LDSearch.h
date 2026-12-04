#pragma once

#include <functional>
#include <string>
#include <vector>

namespace ld_search {
using GenotypeReader = std::function<void(int, std::vector<double>&)>;

struct Input {
    const std::vector<int>& targets_;
    double window_size_;
    double alpha_;
    bool include_self_;
    const std::vector<int>& include_;
    const std::vector<int>& chromosomes_;
    const std::vector<int>& positions_;
    const std::vector<std::string>& snp_names_;
    const GenotypeReader& read_genotype_;
};

struct Result {
    std::vector<std::vector<std::string>> snp_;
    std::vector<std::vector<double>> correlations_;
    std::vector<double> r2_;
    std::vector<double> md_r2_;
    std::vector<double> max_r2_;
    std::vector<std::string> max_r2_snp_;
    std::vector<double> d_l_;
    std::vector<double> d_r_;
    std::vector<int> snp_count_;
    std::vector<std::string> left_snp_;
    std::vector<std::string> right_snp_;
};

Result estimate(const Input& input);
void write_blocks(const Input& input, const std::vector<double>& mu,
                  const std::string& output_prefix);
} // namespace ld_search
