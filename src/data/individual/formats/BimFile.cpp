#include "data/individual/formats/BimFile.h"

#include "infra/string_utils.h"

#include <istream>
#include <string>

namespace bim_file {
Records read_token_bim(std::istream& input) {
    Records records;
    int int_token = 0;
    std::string text_token = "0";
    double double_token = 0.0;
    std::string str_buf;
    while (input) {
        input >> int_token;
        if (input.eof()) break;
        records.chromosomes_.push_back(int_token);
        input >> str_buf;
        records.snp_names_.push_back(str_buf);
        input >> double_token;
        records.genetic_distances_.push_back(double_token);
        input >> int_token;
        records.positions_.push_back(int_token);
        input >> text_token;
        to_upper(text_token);
        records.allele1_.push_back(text_token);
        input >> text_token;
        to_upper(text_token);
        records.allele2_.push_back(text_token);
    }
    return records;
}
} // namespace bim_file
