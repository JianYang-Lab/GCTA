#pragma once

#include <string>
#include <vector>

namespace plink_writer {
struct Sample {
    std::string family_id_;
    std::string individual_id_;
    std::string father_id_;
    std::string mother_id_;
    int sex_;
    double phenotype_;
};

struct Marker {
    int chromosome_;
    std::string name_;
    double genetic_distance_;
    int position_;
    std::string allele1_;
    std::string allele2_;
};

struct Input {
    const std::vector<Sample>& samples_;
    const std::vector<Marker>& markers_;
    const std::vector<std::vector<bool>>& snp1_;
    const std::vector<std::vector<bool>>& snp2_;
    const std::vector<int>& include_;
    const std::vector<int>& keep_;
};

struct DosageInput {
    const std::vector<std::vector<float>>& dosage_;
    const std::vector<int>& include_;
    const std::vector<int>& keep_;
    int snp_count_;
    int individual_count_;
    std::vector<std::vector<bool>>& snp1_;
    std::vector<std::vector<bool>>& snp2_;
};

void write(const Input& input, const std::string& output_prefix);
void to_hard_call(const DosageInput& input);
} // namespace plink_writer
