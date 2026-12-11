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
// as a whitespace token stream, uppercasing alleles. A chromosome token that
// is not an integer is a data error rather than a bogus record followed by
// silent truncation of the rest of the file.
Records read_token_bim(std::istream& input, const std::string& bimfile);
} // namespace bim_file
