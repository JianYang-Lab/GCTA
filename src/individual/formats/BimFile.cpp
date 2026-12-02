#include "individual/formats/BimFile.h"

#include "infra/utils.hpp"

#include <istream>
#include <string>

namespace BimFile {
Records readTokenBim(std::istream& input) {
    Records records;
    int int_token = 0;
    std::string text_token = "0";
    double double_token = 0.0;
    std::string str_buf;
    while (input) {
        input >> int_token;
        if (input.eof()) break;
        records.chromosomes.push_back(int_token);
        input >> str_buf;
        records.snpNames.push_back(str_buf);
        input >> double_token;
        records.geneticDistances.push_back(double_token);
        input >> int_token;
        records.positions.push_back(int_token);
        input >> text_token;
        uppercase_legacy(text_token);
        records.allele1.push_back(text_token);
        input >> text_token;
        uppercase_legacy(text_token);
        records.allele2.push_back(text_token);
    }
    return records;
}
} // namespace BimFile
