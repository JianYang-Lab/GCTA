#include "individual/SnpFilter.h"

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

bool checkResult(const SnpFilter::Result& result,
                 const std::map<std::string, int>& expectedMap,
                 const std::vector<int>& expectedInclude,
                 const std::string& label) {
    return check(result.snpNameMap == expectedMap, label + " map differs") &&
           check(result.include == expectedInclude, label + " include differs");
}

bool testMafMin() {
    const std::map<std::string, int> names{{"rs1", 0}, {"rs2", 1}, {"rs3", 2}};
    const std::vector<double> mu{0.1, 0.5, 0.9};
    const SnpFilter::Result result = SnpFilter::filterMafMin(names, mu, 0.2);
    return checkResult(result, {{"rs2", 1}, {"rs3", 2}}, {1, 2}, "MAF minimum");
}

bool testMafMax() {
    const std::map<std::string, int> names{{"rs1", 0}, {"rs2", 1}, {"rs3", 2}};
    const std::vector<double> mu{0.1, 0.5, 0.9};
    const SnpFilter::Result result = SnpFilter::filterMafMax(names, mu, 0.2);
    return checkResult(result, {{"rs1", 0}}, {0}, "MAF maximum");
}

bool testMafBoundary() {
    const std::map<std::string, int> names{{"rs1", 0}};
    const std::vector<double> mu{0.4};
    const SnpFilter::Result minResult = SnpFilter::filterMafMin(names, mu, 0.2);
    const SnpFilter::Result maxResult = SnpFilter::filterMafMax(names, mu, 0.2);
    return checkResult(minResult, {}, {}, "boundary excluded by minimum") &&
           checkResult(maxResult, {{"rs1", 0}}, {0}, "boundary kept by maximum");
}

bool testMafEmptyInput() {
    const SnpFilter::Result minResult = SnpFilter::filterMafMin({}, {}, 0.2);
    const SnpFilter::Result maxResult = SnpFilter::filterMafMax({}, {}, 0.2);
    return checkResult(minResult, {}, {}, "empty minimum") &&
           checkResult(maxResult, {}, {}, "empty maximum");
}

bool testMafOrder() {
    const std::map<std::string, int> names{{"b", 2}, {"a", 0}, {"c", 1}};
    const std::vector<double> mu{0.5, 0.5, 0.5};
    const SnpFilter::Result result = SnpFilter::filterMafMin(names, mu, 0.2);
    return checkResult(result, names, {0, 1, 2}, "include order is stable-sorted");
}

} // namespace

bool testNamesInRegion() {
    const std::vector<int> include{0, 1, 2};
    const std::vector<int> chr{1, 1, 2};
    const std::vector<int> bp{100, 150, 200};
    const std::vector<std::string> names{"a", "b", "c"};
    bool ok = check(SnpFilter::namesInRegion(include, chr, bp, names, 1, 140, 20) ==
                        std::vector<std::string>{"b"},
                    "region window differs");
    ok = check(SnpFilter::namesInRegion(include, chr, bp, names, 1, 140, 100) ==
                   std::vector<std::string>({"a", "b"}),
               "wide region window differs") &&
         ok;
    ok = check(SnpFilter::namesInRegion(include, chr, bp, names, 3, 100, 1000).empty(),
               "region on another chromosome is not empty") &&
         ok;
    return ok;
}

bool testFilterTargetList() {
    const std::map<std::string, int> all{{"a", 0}, {"b", 1}, {"c", 2}};
    std::map<std::string, int> selected{{"b", 1}};
    const std::vector<std::string> retained =
        SnpFilter::filterTargetList(all, selected, {"c", "x", "a", "b"});
    return check(retained == std::vector<std::string>{"c", "a", "b"},
                 "retained target names differ") &&
           check(selected == std::map<std::string, int>{{"a", 0}, {"b", 1}, {"c", 2}},
                 "selected target map differs");
}

bool testFilterTargetListEmptyRequest() {
    const std::map<std::string, int> all{{"a", 0}};
    std::map<std::string, int> selected{{"a", 0}};
    const std::vector<std::string> retained = SnpFilter::filterTargetList(all, selected, {});
    return check(retained.empty(), "empty request retained names") &&
           check(selected == std::map<std::string, int>{{"a", 0}}, "empty request changed selection");
}

bool testFilterChrRange() {
    const std::map<std::string, int> names{{"a", 0}, {"b", 1}, {"c", 2}};
    const std::vector<int> chr{1, 2, 3};
    bool ok = checkResult(SnpFilter::filterChrRange(names, chr, 2, 3), {{"b", 1}, {"c", 2}}, {1, 2},
                          "chromosome range");
    ok = checkResult(SnpFilter::filterChrRange(names, chr, 2, 2), {{"b", 1}}, {1},
                     "single chromosome") &&
         ok;
    ok = checkResult(SnpFilter::filterChrRange(names, chr, 4, 5), {}, {},
                     "out-of-range chromosomes") &&
         ok;
    return ok;
}

int main() {
    bool ok = true;
    ok = testMafMin() && ok;
    ok = testMafMax() && ok;
    ok = testMafBoundary() && ok;
    ok = testMafEmptyInput() && ok;
    ok = testMafOrder() && ok;
    ok = testNamesInRegion() && ok;
    ok = testFilterTargetList() && ok;
    ok = testFilterTargetListEmptyRequest() && ok;
    ok = testFilterChrRange() && ok;
    if (!ok) return 1;
    std::cout << "snp_filter tests passed" << std::endl;
    return 0;
}
