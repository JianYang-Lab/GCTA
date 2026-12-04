#include "data/individual/SnpSet.h"

#include <algorithm>
#include <istream>
#include <map>
#include <set>
#include <string>
#include <vector>

std::vector<std::string> snp_set::read_name_list(std::istream& input) {
    std::string str_buf;
    std::vector<std::string> names;
    while (input >> str_buf) {
        names.push_back(str_buf);
        std::getline(input, str_buf);
    }
    return names;
}

snp_set::ParseResult snp_set::parse(
    std::istream& input, const std::map<std::string, int>& genotype_name_map) {
    std::string str_buf;
    std::vector<std::string> vs_buf, snpset_buf;
    std::set<std::string> snp_uniq_set_buf;
    ParseResult result;
    while (input >> str_buf) {
        if (str_buf != "END" && str_buf != "end") vs_buf.push_back(str_buf);
        else {
            if (vs_buf.empty()) continue;
            result.set_names_.push_back(vs_buf[0]);
            snp_uniq_set_buf.clear();
            for (std::size_t i = 1; i < vs_buf.size(); i++) {
                if (genotype_name_map.find(vs_buf[i]) != genotype_name_map.end()) {
                    if (snp_uniq_set_buf.find(vs_buf[i]) != snp_uniq_set_buf.end()) continue;
                    snp_uniq_set_buf.insert(vs_buf[i]);

                    snpset_buf.push_back(vs_buf[i]);
                    result.snp_names_.push_back(vs_buf[i]);
                }
            }
            vs_buf.clear();
            result.snp_sets_.push_back(snpset_buf);
            snpset_buf.clear();
        }
    }
    result.snp_names_.erase(std::unique(result.snp_names_.begin(), result.snp_names_.end()),
                            result.snp_names_.end());
    return result;
}
