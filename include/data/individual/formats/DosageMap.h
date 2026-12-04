#pragma once

#include <istream>
#include <map>
#include <string>
#include <vector>

namespace dosage_map {
struct Mach {
    std::vector<std::string> snp_names_;
    std::vector<std::string> first_alleles_;
    std::vector<std::string> second_alleles_;
    std::vector<double> rsq_;
};

struct MachFilter {
    std::map<std::string, int> keep_;
    std::map<std::string, int> blup_;
    std::map<std::string, int> remove_;
    bool keep_enabled_ = false;
    bool blup_enabled_ = false;
    bool remove_enabled_ = false;
};

struct MachIndividuals {
    std::vector<std::string> family_ids_;
    std::vector<std::string> individual_ids_;
    std::vector<std::string> ids_;
    std::vector<int> selected_;
};

struct MachDosage {
    std::vector<std::vector<float>> values_;
    bool missing_ = false;
};

struct Beagle {
    std::vector<int> chromosomes_;
    std::vector<std::string> snp_names_;
    std::vector<int> positions_;
    std::vector<std::string> first_alleles_;
    std::vector<std::string> second_alleles_;
    std::vector<double> rsq_;
};

struct RsqUpdate {
    std::vector<double> values_;
    int updated_ = 0;
};

struct RsqFilter {
    std::map<std::string, int> snp_name_map_;
    std::vector<int> include_;
};

Mach read_mach(std::istream& input, const std::string& filename);
Mach read_mach_gz(std::istream& input, const std::string& filename);
MachFilter read_mach_filter(const std::string& keep_file,
                            const std::string& remove_file,
                            const std::string& blup_file);
MachIndividuals read_mach_individuals(std::istream& input, const MachFilter& filter);
MachDosage read_mach_dosage(std::istream& input, int snp_count,
                            const std::vector<int>& snp_mask, int retained_snp_count,
                            const std::vector<int>& selected);
Beagle read_beagle(std::istream& input, const std::string& filename);
// Reads the BEAGLE header's sample IDs after the first three columns, then
// the per-SNP dosage rows. Both use the legacy 10 MB line buffer, and a
// final unterminated dosage row is dropped.
std::vector<std::string> read_beagle_samples(std::istream& input);
std::vector<std::vector<float>> read_beagle_dosage(
    std::istream& input, const std::vector<std::string>& snp_names,
    const std::vector<int>& snp_mask, const std::vector<int>& individual_mask,
    int retained_snp_count, int retained_individual_count);
RsqUpdate read_rsq(std::istream& input,
                   const std::map<std::string, int>& snp_name_map,
                   int snp_count);
RsqFilter filter_rsq(const std::map<std::string, int>& snp_name_map,
                     const std::vector<double>& imp_rsq,
                     double cutoff);
} // namespace dosage_map
