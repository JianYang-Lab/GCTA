#include "data/individual/formats/FamFile.h"

#include <cstdlib>
#include <istream>
#include <string>

namespace fam_file {
Records read_token_fam(std::istream& input) {
    Records records;
    std::string token;
    while (input) {
        input >> token;
        if (input.eof()) break;
        records.family_ids_.push_back(token);
        input >> token;
        records.individual_ids_.push_back(token);
        input >> token;
        records.father_ids_.push_back(token);
        input >> token;
        records.mother_ids_.push_back(token);
        input >> token;
        records.sexes_.push_back(std::atoi(token.c_str()));
        input >> token;
        records.phenotypes_.push_back(std::atoi(token.c_str()));
    }
    return records;
}
} // namespace fam_file
