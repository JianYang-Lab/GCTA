#include "analysis/mendelian_randomization/MRAnalysis.h"

#include <algorithm>
#include <map>
#include <string>
#include <vector>

namespace mr {

void update_id_map_kp(const std::vector<std::string>& id_list, std::map<std::string, int>& id_map, std::vector<int>& keep) {
    std::map<std::string, int> remaining(id_map);
    for (const std::string& id : id_list) remaining.erase(id);
    for (const auto& item : remaining) id_map.erase(item.first);
    keep.clear();
    for (const auto& item : id_map) keep.push_back(item.second);
    std::stable_sort(keep.begin(), keep.end());
}

void update_id_map_rm(const std::vector<std::string>& id_list, std::map<std::string, int>& id_map, std::vector<int>& keep) {
    for (const std::string& id : id_list) id_map.erase(id);
    keep.clear();
    for (const auto& item : id_map) keep.push_back(item.second);
    std::stable_sort(keep.begin(), keep.end());
}

} // namespace mr
