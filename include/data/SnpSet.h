#ifndef GCTA2_SNP_SET_H
#define GCTA2_SNP_SET_H

#include <istream>
#include <map>
#include <string>
#include <vector>

namespace SnpSet {

struct ParseResult {
    std::vector<std::string> setNames;
    std::vector<std::vector<std::string>> snpSets;
    std::vector<std::string> snpNames;
};

std::vector<std::string> readNameList(std::istream& input);

ParseResult parse(std::istream& input, const std::map<std::string, int>& genotypeNameMap);

} // namespace SnpSet

#endif
