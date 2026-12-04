#include "data/individual/SnpFilter.h"

#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool check_result(const snp_filter::Result& result,
                  const std::map<std::string, int>& expected_map,
                  const std::vector<int>& expected_include,
                  const std::string& label) {
    return check(result.snp_name_map_ == expected_map, label + " map differs") &&
           check(result.include_ == expected_include, label + " include differs");
}

bool test_maf_min() {
    const std::map<std::string, int> names{{"rs1", 0}, {"rs2", 1}, {"rs3", 2}};
    const std::vector<double> mu{0.1, 0.5, 0.9};
    const snp_filter::Result result = snp_filter::filter_maf_min(names, mu, 0.2);
    return check_result(result, {{"rs2", 1}, {"rs3", 2}}, {1, 2}, "MAF minimum");
}

bool test_maf_max() {
    const std::map<std::string, int> names{{"rs1", 0}, {"rs2", 1}, {"rs3", 2}};
    const std::vector<double> mu{0.1, 0.5, 0.9};
    const snp_filter::Result result = snp_filter::filter_maf_max(names, mu, 0.2);
    return check_result(result, {{"rs1", 0}}, {0}, "MAF maximum");
}

bool test_maf_boundary() {
    const std::map<std::string, int> names{{"rs1", 0}};
    const std::vector<double> mu{0.4};
    const snp_filter::Result min_result = snp_filter::filter_maf_min(names, mu, 0.2);
    const snp_filter::Result max_result = snp_filter::filter_maf_max(names, mu, 0.2);
    return check_result(min_result, {}, {}, "boundary excluded by minimum") &&
           check_result(max_result, {{"rs1", 0}}, {0}, "boundary kept by maximum");
}

bool test_maf_empty_input() {
    const snp_filter::Result min_result = snp_filter::filter_maf_min({}, {}, 0.2);
    const snp_filter::Result max_result = snp_filter::filter_maf_max({}, {}, 0.2);
    return check_result(min_result, {}, {}, "empty minimum") &&
           check_result(max_result, {}, {}, "empty maximum");
}

bool test_maf_order() {
    const std::map<std::string, int> names{{"b", 2}, {"a", 0}, {"c", 1}};
    const std::vector<double> mu{0.5, 0.5, 0.5};
    const snp_filter::Result result = snp_filter::filter_maf_min(names, mu, 0.2);
    return check_result(result, names, {0, 1, 2}, "include order is stable-sorted");
}

} // namespace

bool test_names_in_region() {
    const std::vector<int> include{0, 1, 2};
    const std::vector<int> chr{1, 1, 2};
    const std::vector<int> bp{100, 150, 200};
    const std::vector<std::string> names{"a", "b", "c"};
    bool ok = check(snp_filter::names_in_region(include, chr, bp, names, 1, 140, 20) ==
                        std::vector<std::string>{"b"},
                    "region window differs");
    ok = check(snp_filter::names_in_region(include, chr, bp, names, 1, 140, 100) ==
                   std::vector<std::string>({"a", "b"}),
               "wide region window differs") &&
         ok;
    ok = check(snp_filter::names_in_region(include, chr, bp, names, 3, 100, 1000).empty(),
               "region on another chromosome is not empty") &&
         ok;
    return ok;
}

bool test_filter_target_list() {
    const std::map<std::string, int> all{{"a", 0}, {"b", 1}, {"c", 2}};
    std::map<std::string, int> selected{{"b", 1}};
    const std::vector<std::string> retained =
        snp_filter::filter_target_list(all, selected, {"c", "x", "a", "b"});
    return check(retained == std::vector<std::string>{"c", "a", "b"},
                 "retained target names differ") &&
           check(selected == std::map<std::string, int>{{"a", 0}, {"b", 1}, {"c", 2}},
                 "selected target map differs");
}

bool test_filter_target_list_empty_request() {
    const std::map<std::string, int> all{{"a", 0}};
    std::map<std::string, int> selected{{"a", 0}};
    const std::vector<std::string> retained = snp_filter::filter_target_list(all, selected, {});
    return check(retained.empty(), "empty request retained names") &&
           check(selected == std::map<std::string, int>{{"a", 0}}, "empty request changed selection");
}

bool test_filter_chr_range() {
    const std::map<std::string, int> names{{"a", 0}, {"b", 1}, {"c", 2}};
    const std::vector<int> chr{1, 2, 3};
    bool ok = check_result(snp_filter::filter_chr_range(names, chr, 2, 3), {{"b", 1}, {"c", 2}}, {1, 2},
                           "chromosome range");
    ok = check_result(snp_filter::filter_chr_range(names, chr, 2, 2), {{"b", 1}}, {1},
                      "single chromosome") &&
         ok;
    ok = check_result(snp_filter::filter_chr_range(names, chr, 4, 5), {}, {},
                      "out-of-range chromosomes") &&
         ok;
    return ok;
}

int main() {
    bool ok = true;
    ok = test_maf_min() && ok;
    ok = test_maf_max() && ok;
    ok = test_maf_boundary() && ok;
    ok = test_maf_empty_input() && ok;
    ok = test_maf_order() && ok;
    ok = test_names_in_region() && ok;
    ok = test_filter_target_list() && ok;
    ok = test_filter_target_list_empty_request() && ok;
    ok = test_filter_chr_range() && ok;
    if (!ok) return 1;
    std::cout << "snp_filter tests passed" << std::endl;
    return 0;
}
