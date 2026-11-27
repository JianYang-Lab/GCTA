#ifndef POPULATION_H
#define POPULATION_H

#include <map>
#include <string>
#include <vector>

namespace Population {
    struct PaaInput {
        const std::vector<int> &include;
        const std::vector<int> &keep;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        const std::map<std::string, int> &snpNameMap;
        const std::vector<std::string> &referenceAlleles;
        const std::vector<double> &mu;
        const std::vector<std::string> &familyIds;
        const std::vector<std::string> &individualIds;
    };

    void writePaa(const std::string &ancestralAlleleFile, const PaaInput &input,
                  const std::string &outputPrefix);
}

#endif
