#pragma once

#include <string>
#include <vector>

namespace genotype_text_writer {
struct Input {
    const std::vector<int>& include_;
    const std::vector<int>& keep_;
    const std::vector<std::vector<bool>>& snp1_;
    const std::vector<std::vector<bool>>& snp2_;
    const std::vector<std::vector<float>>& dosage_;
    const std::vector<std::string>& family_ids_;
    const std::vector<std::string>& individual_ids_;
    const std::vector<std::string>& snp_names_;
    const std::vector<std::string>& first_alleles_;
    const std::vector<std::string>& reference_alleles_;
    const std::vector<double>& mu_;
    bool dosage_mode_;
};

void write_x_mat(bool miss_with_mu, bool standardize, const Input& input,
                 const std::string& output_prefix);
void write_frequencies(const Input& input, const std::string& output_prefix);
} // namespace genotype_text_writer
