#include "data/individual/IdMap.h"

#include "infra/vector_utils.h"

#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
    if (!has_duplicate(std::vector<int>{1, 2, 1}) || has_duplicate(std::vector<int>{1, 2, 3})) {
        return fail("duplicate detection failed");
    }
    std::vector<int> unique{3, 1, 3, 2, 1};
    sort_unique(unique);
    if (unique != std::vector<int>({1, 2, 3})) return fail("duplicate removal failed");

    std::vector<std::string> primary{"b", "a", "c"};
    std::vector<int> values{2, 1, 2, 1};
    std::vector<int> secondary{30, 40, 10, 20};
    auto indices = argsort(values, secondary);
    if (indices != std::vector<size_t>({3, 1, 2, 0})) return fail("two-key sorting failed");
    if (!argsort(values, std::vector<int>{1}).empty()) return fail("mismatched sort inputs were accepted");

    std::vector<uint32_t> first_indices, second_indices;
    common_indices(primary, std::vector<std::string>{"c", "a"}, first_indices, second_indices);
    if (first_indices != std::vector<uint32_t>({1, 2}) || second_indices != std::vector<uint32_t>({1, 0})) {
        return fail("common-index mapping failed");
    }
    common_indices_sorted_first(primary, primary, first_indices, second_indices);
    if (first_indices != std::vector<uint32_t>({0, 1, 2}) || second_indices != first_indices) {
        return fail("identical common-index mapping failed");
    }

    std::vector<std::vector<int>> combinations;
    cartesian_product(std::vector<std::vector<int>>{{1, 2}, {3, 4}}, combinations);
    if (combinations != std::vector<std::vector<int>>({{1, 3}, {1, 4}, {2, 3}, {2, 4}})) {
        return fail("vector permutation failed");
    }
    cartesian_product({}, combinations);
    if (combinations.size() != 5 || !combinations.back().empty()) return fail("empty permutation failed");
    if (fixed_to_string(1.25, 2) != "1.25" || fixed_to_string(2.0) != "2.000000") {
        return fail("precision formatting failed");
    }
    bool found = false;
    if (index_of(primary, std::string("c"), found) != 2 || !found) return fail("existing element search failed");
    if (index_of(primary, std::string("missing"), found) != -1 || found) return fail("missing element search failed");

    std::map<std::string, int> id_map{{"a", 30}, {"b", 40}, {"c", 10}, {"d", 20}};
    std::vector<int> keep{9};
    keep_id_map({"a", "c"}, id_map, keep);
    if (id_map != std::map<std::string, int>({{"a", 30}, {"c", 10}})) return fail("id-map keep failed");
    if (keep != std::vector<int>({10, 30})) return fail("id-map keep ordering failed");

    id_map = {{"a", 5}, {"b", 2}, {"c", 3}};
    keep_id_map({"a", "a"}, id_map, keep);
    if (id_map != std::map<std::string, int>({{"a", 5}})) return fail("duplicate id-map keep failed");
    if (keep != std::vector<int>({5})) return fail("duplicate id-map keep ordering failed");

    id_map = {{"a", 1}, {"b", 2}};
    keep_id_map({"missing", "missing"}, id_map, keep);
    if (!id_map.empty() || !keep.empty()) return fail("unknown id-map keep did not empty the map");

    id_map = {{"a", 30}, {"b", 10}, {"c", 20}};
    remove_id_map({"b"}, id_map, keep);
    if (id_map != std::map<std::string, int>({{"a", 30}, {"c", 20}})) return fail("id-map removal failed");
    if (keep != std::vector<int>({20, 30})) return fail("id-map removal ordering failed");

    keep = {7};
    remove_id_map({}, id_map, keep);
    if (id_map != std::map<std::string, int>({{"a", 30}, {"c", 20}})) return fail("empty id-map removal changed the map");
    if (keep != std::vector<int>({20, 30})) return fail("empty id-map removal did not rebuild keep");

    keep_id_map({}, id_map, keep);
    if (!id_map.empty() || !keep.empty()) return fail("empty id-map keep did not empty the map");

    id_map = {{"a", 5}, {"b", 1}, {"c", 5}, {"d", 1}};
    remove_id_map({"b", "b", "missing"}, id_map, keep);
    if (id_map != std::map<std::string, int>({{"a", 5}, {"c", 5}, {"d", 1}})) {
        return fail("duplicate id-map removal failed");
    }
    if (keep != std::vector<int>({1, 5, 5})) return fail("duplicate id-map values were not kept");

    std::map<std::string, int> membership{{"b", 7}, {"d", 2}};
    if (membership_mask({"a", "b", "c", "d"}, membership) != std::vector<int>({0, 1, 0, 1})) {
        return fail("membership mask failed");
    }
    if (!membership_mask({}, membership).empty()) return fail("empty membership mask failed");
    if (membership_mask({"a", "b"}, {}) != std::vector<int>({0, 0})) {
        return fail("membership mask accepted an empty index");
    }

    return 0;
}
