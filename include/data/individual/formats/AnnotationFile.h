#pragma once

#include <istream>
#include <map>
#include <string>
#include <vector>

namespace annotation_file {
// Reads FID, IID and sex code (1/2/M/F), updating sex in id-map order.
// Errors on unknown codes and when any kept individual is unconfirmed.
int read_sex_codes(std::istream& input, const std::map<std::string, int>& id_map,
                   const std::vector<int>& keep, int individual_count,
                   std::vector<int>& sex, const std::string& filename);
// Reads SNP name and reference allele, updating refA/otherA and returning
// the number of matched SNPs.
int read_ref_alleles(std::istream& input, const std::map<std::string, int>& snp_name_map,
                     const std::vector<std::string>& allele1,
                     const std::vector<std::string>& allele2,
                     std::vector<std::string>& ref_a,
                     std::vector<std::string>& other_a);
// Reads SNP name, reference allele and frequency. mu is cleared and sized
// to snpCount with zeros before applying fbuf*2 (or (1-fbuf)*2) updates.
int read_frequencies(std::istream& input, const std::map<std::string, int>& snp_name_map,
                     const std::vector<std::string>& allele1,
                     const std::vector<std::string>& allele2,
                     const std::vector<std::string>& ref_a,
                     std::vector<double>& mu, int snp_count);
} // namespace annotation_file
