#pragma once

#include <string>
#include <vector>

namespace project_loading {
struct Input {
    const std::vector<int>& keep_;
    const std::vector<std::vector<bool>>& snp1_;
    const std::vector<std::vector<bool>>& snp2_;
    std::vector<int>& include_;
    const std::vector<std::string>& snp_names_;
    const std::vector<std::string>& first_alleles_;
    const std::vector<std::string>& second_alleles_;
    std::vector<std::string>& reference_alleles_;
    const std::vector<std::string>& family_ids_;
    const std::vector<std::string>& individual_ids_;
};

template <typename T>
void project(const std::string& loading_prefix, const std::string& output_prefix,
             int output_count, const Input& input);

extern template void project<float>(const std::string&, const std::string&, int, const Input&);
extern template void project<double>(const std::string&, const std::string&, int, const Input&);
} // namespace project_loading
