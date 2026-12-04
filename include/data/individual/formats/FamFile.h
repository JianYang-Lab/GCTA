#pragma once

#include <istream>
#include <string>
#include <vector>

namespace fam_file {
struct Records {
    std::vector<std::string> family_ids_;
    std::vector<std::string> individual_ids_;
    std::vector<std::string> father_ids_;
    std::vector<std::string> mother_ids_;
    std::vector<int> sexes_;
    std::vector<double> phenotypes_;
};

// Reads FID, IID, father, mother, sex and phenotype as a whitespace token
// stream. Sex and phenotype use atoi semantics; a row short of six tokens
// reuses the last token, and trailing tokens start another row.
Records read_token_fam(std::istream& input);
} // namespace fam_file
