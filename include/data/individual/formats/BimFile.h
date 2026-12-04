#pragma once

#include <istream>
#include <string>
#include <vector>

namespace bim_file {
struct Records {
    std::vector<int> chromosomes_;
    std::vector<std::string> snp_names_;
    std::vector<double> genetic_distances_;
    std::vector<int> positions_;
    std::vector<std::string> allele1_;
    std::vector<std::string> allele2_;
};

// Reads chromosome, SNP ID, genetic distance, base position and both alleles
// as a whitespace token stream, uppercasing alleles. Failed numeric
// extractions keep the previous token semantics of the legacy reader.
Records read_token_bim(std::istream& input);
} // namespace bim_file
