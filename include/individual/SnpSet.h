#pragma once

#include <istream>
#include <map>
#include <string>
#include <vector>

namespace snp_set {

struct ParseResult {
    std::vector<std::string> set_names_;
    std::vector<std::vector<std::string>> snp_sets_;
    std::vector<std::string> snp_names_;
};

std::vector<std::string> read_name_list(std::istream& input);

ParseResult parse(std::istream& input, const std::map<std::string, int>& genotype_name_map);

} // namespace snp_set
