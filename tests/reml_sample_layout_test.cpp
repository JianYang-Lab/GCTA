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

// Noncontiguous keep order, a shuffled phenotype file with an unknown ID, and
// a known sample filtered out of keep. F1:A is kept twice, so the map must keep
// row 2 and the phenotype must fill row 2 while row 4 stays zero; a later
// record for F1:A must overwrite its earlier value. F3:C carries a numeric
// prefix so atof is exercised rather than a whole-string conversion.
bool testPrimitiveSampleMap() {
    const std::vector<std::string> familyIds = {
        "F1", "F2", "F3", "F4", "F5", "F1"};
    const std::vector<std::string> individualIds = {
        "A", "B", "C", "D", "E", "A"};
    const std::vector<int> keep = {4, 2, 0, 3, 0};

    const REMLSampleLayout::SampleMap samples =
        REMLSampleLayout::makeSampleMap(familyIds, individualIds, keep);

    bool ok = expectIds(samples.ids,
                        {"F5:E", "F3:C", "F1:A", "F4:D", "F1:A"},
                        "primitive sample ids");
    ok = check(samples.idRows.size() == 4,
               "primitive sample map has "
                   + std::to_string(samples.idRows.size())
                   + " rows, expected 4") && ok;
    ok = expectRow(samples.idRows, "F5:E", 0, "primitive sample map") && ok;
    ok = expectRow(samples.idRows, "F3:C", 1, "primitive sample map") && ok;
    ok = expectRow(samples.idRows, "F1:A", 2, "primitive sample map") && ok;
    ok = expectRow(samples.idRows, "F4:D", 3, "primitive sample map") && ok;
    ok = expectAbsent(samples.idRows, "F2:B", "primitive sample map") && ok;
    ok = expectAbsent(samples.idRows, "GHOST:Z", "primitive sample map") && ok;
    return ok;
}

template<typename Scalar>
bool testPrimitiveFillPhenotype() {
    const std::vector<std::string> familyIds = {
        "F1", "F2", "F3", "F4", "F5", "F1"};
    const std::vector<std::string> individualIds = {
        "A", "B", "C", "D", "E", "A"};
    const std::vector<int> keep = {4, 2, 0, 3, 0};
    const std::vector<std::string> phenotypeIDs = {
        "F4:D", "GHOST:Z", "F1:A", "F3:C", "F2:B", "F5:E", "F1:A"};
    const std::vector<std::vector<std::string>> phenotypeValues = {
        {"1.25", "10"},
        {"777", "888"},
        {"2.5", "20"},
        {"3.75tail", "30"},
        {"9", "90"},
        {"4.5", "40"},
        {"5.25", "50"}};

    const REMLSampleLayout::SampleMap samples =
        REMLSampleLayout::makeSampleMap(familyIds, individualIds, keep);

    bool ok = true;
    {
        const REMLSampleLayout::Vector<Scalar> phenotype =
            REMLSampleLayout::fillPhenotype<Scalar>(
                samples.idRows, static_cast<int>(keep.size()), phenotypeIDs,
                phenotypeValues, 1);
        ok = expectPhenotype(phenotype, {4.5, 3.75, 5.25, 1.25, 0.0},
                             "primitive first-trait phenotype") && ok;
    }
    {
        const REMLSampleLayout::Vector<Scalar> phenotype =
            REMLSampleLayout::fillPhenotype<Scalar>(
                samples.idRows, static_cast<int>(keep.size()), phenotypeIDs,
                phenotypeValues, 2);
        ok = expectPhenotype(phenotype, {40.0, 30.0, 50.0, 10.0, 0.0},
                             "primitive second-trait phenotype") && ok;
    }
    return ok;
}

// alignPhenotype is makeSampleMap followed by fillPhenotype, so every field
// must match the primitives on the same inputs.
template<typename Scalar>
bool testCompositionEquality() {
    const std::vector<std::string> familyIds = {
        "F1", "F2", "F3", "F4", "F5", "F1"};
    const std::vector<std::string> individualIds = {
        "A", "B", "C", "D", "E", "A"};
    const std::vector<int> keep = {4, 2, 0, 3, 0};
    const std::vector<std::string> phenotypeIDs = {
        "F4:D", "GHOST:Z", "F1:A", "F3:C", "F2:B", "F5:E", "F1:A"};
    const std::vector<std::vector<std::string>> phenotypeValues = {
        {"1.25", "10"},
        {"777", "888"},
        {"2.5", "20"},
        {"3.75tail", "30"},
        {"9", "90"},
        {"4.5", "40"},
        {"5.25", "50"}};

    const REMLSampleLayout::SampleMap samples =
        REMLSampleLayout::makeSampleMap(familyIds, individualIds, keep);

    bool ok = true;
    for(int trait = 1; trait <= 2; trait++) {
        const std::string label = "composition trait " + std::to_string(trait);
        const REMLSampleLayout::Layout<Scalar> layout =
            REMLSampleLayout::alignPhenotype<Scalar>(
                familyIds, individualIds, keep, phenotypeIDs, phenotypeValues,
                trait);
        const REMLSampleLayout::Vector<Scalar> phenotype =
            REMLSampleLayout::fillPhenotype<Scalar>(
                samples.idRows, static_cast<int>(keep.size()), phenotypeIDs,
                phenotypeValues, trait);
        ok = check(layout.ids == samples.ids, label + " ids differ") && ok;
        ok = check(layout.idRows == samples.idRows,
                   label + " id map differs") && ok;
        ok = check(layout.phenotype.size() == phenotype.size(),
                   label + " phenotype size differs") && ok;
        ok = check((layout.phenotype.array() == phenotype.array()).all(),
                   label + " phenotype differs") && ok;
    }
    return ok;
}

// The former MLMA::sampleMap expectations, now expressed on the shared
// primitive: repeated keep rows append ids but the map keeps the first row.
bool testMigratedMlmaSampleMap() {
    const std::vector<std::string> familyIds = {
        "f1", "f2", "f3", "f1", "f2"};
    const std::vector<std::string> individualIds = {
        "i1", "i2", "i3", "i1", "i2"};
    const std::vector<int> keep = {4, 2, 0, 3, 0};

    const REMLSampleLayout::SampleMap samples =
        REMLSampleLayout::makeSampleMap(familyIds, individualIds, keep);

    bool ok = expectIds(samples.ids,
                        {"f2:i2", "f3:i3", "f1:i1", "f1:i1", "f1:i1"},
                        "migrated MLMA ids");
    ok = check(samples.idRows.size() == 3,
               "migrated MLMA sample map has "
                   + std::to_string(samples.idRows.size())
                   + " rows, expected 3") && ok;
    ok = expectRow(samples.idRows, "f2:i2", 0, "migrated MLMA sample map")
        && ok;
    ok = expectRow(samples.idRows, "f3:i3", 1, "migrated MLMA sample map")
        && ok;
    return expectRow(samples.idRows, "f1:i1", 2, "migrated MLMA sample map")
        && ok;
}

// The former MLMA::phenotype expectations, now expressed on the shared
// primitive: the explicit sample count exceeds the map size for duplicate
// keep rows, and the last record for a known id wins.
template<typename Scalar>
bool testMigratedMlmaPhenotype() {
    const std::vector<std::string> phenotypeIDs = {
        "f3:i3", "absent", "f1:i1", "f2:i2", "f1:i1"};
    const std::vector<std::vector<std::string>> values = {
        {"1.5", "3.5e2"},
        {"9.5", "99.5"},
        {"3.5", "4.5"},
        {"5.5", "-2.25"},
        {"7.5", "8.5"},
    };
    const std::map<std::string, int> sampleIndices = {
        {"f2:i2", 0}, {"f3:i3", 1}, {"f1:i1", 2}};

    bool ok = true;
    {
        const REMLSampleLayout::Vector<Scalar> second =
            REMLSampleLayout::fillPhenotype<Scalar>(
                sampleIndices, 5, phenotypeIDs, values, 2);
        ok = check(second.size() == 5,
                   "migrated MLMA phenotype sample count differs") && ok;
        ok = check(second[1] == 350.0 && second[0] == -2.25
                       && second[2] == 8.5,
                   "migrated MLMA selected column or conversion differs") && ok;
        ok = check(second[3] == 0.0 && second[4] == 0.0,
                   "migrated MLMA untouched samples are not zero") && ok;
    }
    {
        const REMLSampleLayout::Vector<Scalar> first =
            REMLSampleLayout::fillPhenotype<Scalar>(
                sampleIndices, 5, phenotypeIDs, values, 1);
        ok = check(first[1] == 1.5 && first[0] == 5.5 && first[2] == 7.5,
                   "migrated MLMA first column differs") && ok;
        ok = check(first[3] == 0.0 && first[4] == 0.0,
                   "migrated MLMA first column untouched samples are not zero")
            && ok;
    }
    return ok;
}

}

int main() {
    bool success = true;
    success = testKeepOrderAndAlignment<float>() && success;
    success = testKeepOrderAndAlignment<double>() && success;
    success = testDuplicateKeepKeepsFirstRow<float>() && success;
    success = testDuplicateKeepKeepsFirstRow<double>() && success;
    success = testPrimitiveSampleMap() && success;
    success = testPrimitiveFillPhenotype<float>() && success;
    success = testPrimitiveFillPhenotype<double>() && success;
    success = testCompositionEquality<float>() && success;
    success = testCompositionEquality<double>() && success;
    success = testMigratedMlmaSampleMap() && success;
    success = testMigratedMlmaPhenotype<float>() && success;
    success = testMigratedMlmaPhenotype<double>() && success;
    if(!success) {
        std::cerr << "analysis.reml_sample_layout failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_sample_layout passed" << std::endl;
    return 0;
}
