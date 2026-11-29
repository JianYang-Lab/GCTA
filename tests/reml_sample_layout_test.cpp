#include "analysis/REMLSampleLayout.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cstddef>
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

bool expectIds(const std::vector<std::string> &actual,
               const std::vector<std::string> &expected,
               const std::string &label) {
    bool ok = check(actual.size() == expected.size(),
                    label + " size is " + std::to_string(actual.size())
                        + ", expected " + std::to_string(expected.size()));
    const std::size_t common = std::min(actual.size(), expected.size());
    for(std::size_t i = 0; i < common; i++) {
        if(actual[i] == expected[i]) continue;
        ok = check(false, label + " row " + std::to_string(i) + " is \""
                          + actual[i] + "\", expected \"" + expected[i]
                          + "\"");
    }
    return ok;
}

bool expectRow(const std::map<std::string, int> &idRows,
               const std::string &id, int expectedRow,
               const std::string &label) {
    const std::map<std::string, int>::const_iterator iter = idRows.find(id);
    if(iter == idRows.end()) {
        return check(false, label + " has no row for \"" + id + "\"");
    }
    return check(iter->second == expectedRow,
                 label + " row for \"" + id + "\" is "
                     + std::to_string(iter->second) + ", expected "
                     + std::to_string(expectedRow));
}

bool expectAbsent(const std::map<std::string, int> &idRows,
                  const std::string &id, const std::string &label) {
    return check(idRows.find(id) == idRows.end(),
                 label + " unexpectedly has a row for \"" + id + "\"");
}

template<typename Scalar>
bool expectPhenotype(const REMLSampleLayout::Vector<Scalar> &actual,
                     const std::vector<double> &expected,
                     const std::string &label) {
    bool ok = check(actual.size() == static_cast<int>(expected.size()),
                    label + " size is " + std::to_string(actual.size())
                        + ", expected " + std::to_string(expected.size()));
    const std::size_t common =
        std::min(static_cast<std::size_t>(actual.size()), expected.size());
    for(std::size_t i = 0; i < common; i++) {
        if(static_cast<double>(actual(static_cast<int>(i))) == expected[i]) {
            continue;
        }
        ok = check(false, label + " row " + std::to_string(i) + " is "
                          + std::to_string(actual(static_cast<int>(i)))
                          + ", expected " + std::to_string(expected[i]));
    }
    return ok;
}

// keep = {3, 1, 4, 2} deliberately differs from both the sample order and the
// phenotype-file order, so every expected row is forced to come from keep.
// F1:B has no record and stays zero. GHOST:Z is not a sample at all, while
// F1:A is a known sample that was filtered out of keep; both are skipped.
// F2:C appears twice and the later record must win. F3:E carries a numeric
// prefix so atof is exercised rather than a whole-string conversion.
template<typename Scalar>
bool testKeepOrderAndAlignment() {
    const std::vector<std::string> familyIds = {
        "F1", "F1", "F2", "F2", "F3"};
    const std::vector<std::string> individualIds = {
        "A", "B", "C", "D", "E"};
    const std::vector<int> keep = {3, 1, 4, 2};
    const std::vector<std::string> phenotypeIDs = {
        "F3:E", "F2:C", "GHOST:Z", "F1:A", "F2:D", "F2:C"};
    const std::vector<std::vector<std::string>> phenotypeValues = {
        {"9.5abc", "90.5tail"},
        {"2.5", "20.5"},
        {"777", "888"},
        {"5.5", "50.5"},
        {"1.5", "10.5"},
        {"3.75", "30.75"}};
    const std::vector<std::string> expectedIds = {
        "F2:D", "F1:B", "F3:E", "F2:C"};

    bool ok = true;
    {
        const REMLSampleLayout::Layout<Scalar> layout =
            REMLSampleLayout::alignPhenotype<Scalar>(
                familyIds, individualIds, keep, phenotypeIDs, phenotypeValues,
                1);
        ok = expectIds(layout.ids, expectedIds, "first-trait ids") && ok;
        ok = check(layout.idRows.size() == 4,
                   "first-trait id map has "
                       + std::to_string(layout.idRows.size())
                       + " rows, expected 4") && ok;
        ok = expectRow(layout.idRows, "F2:D", 0, "first-trait id map") && ok;
        ok = expectRow(layout.idRows, "F1:B", 1, "first-trait id map") && ok;
        ok = expectRow(layout.idRows, "F3:E", 2, "first-trait id map") && ok;
        ok = expectRow(layout.idRows, "F2:C", 3, "first-trait id map") && ok;
        ok = expectAbsent(layout.idRows, "GHOST:Z", "first-trait id map") && ok;
        ok = expectAbsent(layout.idRows, "F1:A", "first-trait id map") && ok;
        ok = expectPhenotype(layout.phenotype, {1.5, 0.0, 9.5, 3.75},
                             "first-trait phenotype") && ok;
    }
    {
        const REMLSampleLayout::Layout<Scalar> layout =
            REMLSampleLayout::alignPhenotype<Scalar>(
                familyIds, individualIds, keep, phenotypeIDs, phenotypeValues,
                2);
        ok = expectIds(layout.ids, expectedIds, "second-trait ids") && ok;
        ok = expectPhenotype(layout.phenotype, {10.5, 0.0, 90.5, 30.75},
                             "second-trait phenotype") && ok;
    }
    return ok;
}

// A repeated FID:IID in keep cannot add a second map row: insert keeps row 0,
// so the phenotype record fills row 0 and the repeated id string at row 1
// stays zero.
template<typename Scalar>
bool testDuplicateKeepKeepsFirstRow() {
    const std::vector<std::string> familyIds = {"D", "D"};
    const std::vector<std::string> individualIds = {"x", "x"};
    const std::vector<int> keep = {0, 1};
    const std::vector<std::string> phenotypeIDs = {"D:x"};
    const std::vector<std::vector<std::string>> phenotypeValues = {
        {"12.5", "13.5"}};

    const REMLSampleLayout::Layout<Scalar> layout =
        REMLSampleLayout::alignPhenotype<Scalar>(
            familyIds, individualIds, keep, phenotypeIDs, phenotypeValues, 1);
    bool ok = expectIds(layout.ids, {"D:x", "D:x"}, "duplicate ids");
    ok = check(layout.idRows.size() == 1,
               "duplicate id map has " + std::to_string(layout.idRows.size())
                   + " rows, expected 1") && ok;
    ok = expectRow(layout.idRows, "D:x", 0, "duplicate id map") && ok;
    return expectPhenotype(layout.phenotype, {12.5, 0.0},
                           "duplicate phenotype") && ok;
}

}

int main() {
    bool success = true;
    success = testKeepOrderAndAlignment<float>() && success;
    success = testKeepOrderAndAlignment<double>() && success;
    success = testDuplicateKeepKeepsFirstRow<float>() && success;
    success = testDuplicateKeepKeepsFirstRow<double>() && success;
    if(!success) {
        std::cerr << "analysis.reml_sample_layout failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_sample_layout passed" << std::endl;
    return 0;
}
