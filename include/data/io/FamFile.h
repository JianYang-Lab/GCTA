#ifndef FAM_FILE_H
#define FAM_FILE_H

#include <istream>
#include <string>
#include <vector>

namespace FamFile {
    struct Records {
        std::vector<std::string> familyIds;
        std::vector<std::string> individualIds;
        std::vector<std::string> fatherIds;
        std::vector<std::string> motherIds;
        std::vector<int> sexes;
        std::vector<double> phenotypes;
    };

    // Reads FID, IID, father, mother, sex and phenotype as a whitespace token
    // stream. Sex and phenotype use atoi semantics; a row short of six tokens
    // reuses the last token, and trailing tokens start another row.
    Records readTokenFam(std::istream &input);
}

#endif
