#include "individual/formats/FamFile.h"

#include <cstdlib>
#include <istream>
#include <string>

namespace FamFile {
Records readTokenFam(std::istream& input) {
    Records records;
    std::string token;
    while (input) {
        input >> token;
        if (input.eof()) break;
        records.familyIds.push_back(token);
        input >> token;
        records.individualIds.push_back(token);
        input >> token;
        records.fatherIds.push_back(token);
        input >> token;
        records.motherIds.push_back(token);
        input >> token;
        records.sexes.push_back(std::atoi(token.c_str()));
        input >> token;
        records.phenotypes.push_back(std::atoi(token.c_str()));
    }
    return records;
}
} // namespace FamFile
