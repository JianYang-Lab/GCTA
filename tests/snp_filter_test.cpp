#include "data/SnpFilter.h"

#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string &message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool checkResult(const SnpFilter::Result &result,
                 const std::map<std::string, int> &expectedMap,
                 const std::vector<int> &expectedInclude,
                 const std::string &label) {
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

}

int main() {
    bool ok = true;
    ok = testMafMin() && ok;
    ok = testMafMax() && ok;
    ok = testMafBoundary() && ok;
    ok = testMafEmptyInput() && ok;
    ok = testMafOrder() && ok;
    if(!ok) return 1;
    std::cout << "snp_filter tests passed" << std::endl;
    return 0;
}
