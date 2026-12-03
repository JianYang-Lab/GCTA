#include "analysis/population/Population.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
Population::Matrix<Scalar> makeMatrix(std::initializer_list<std::initializer_list<double>> rows) {
    const auto rowCount = static_cast<int>(rows.size());
    const int columnCount = rowCount == 0 ? 0 : static_cast<int>(rows.begin()->size());
    Population::Matrix<Scalar> result(rowCount, columnCount);
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double value : values) result(row, column++) = static_cast<Scalar>(value);
        row++;
    }
    return result;
}

bool checkClose(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

template <typename Scalar>
bool checkMatrix(const Population::Matrix<Scalar>& actual,
                 const Population::Matrix<Scalar>& expected,
                 double tolerance, const char* message) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            if (!checkClose(static_cast<double>(actual(i, j)),
                            static_cast<double>(expected(i, j)), tolerance, message)) {
                std::cerr << " at " << i << "," << j << std::endl;
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool checkValues(const Population::Vector<Scalar>& actual,
                 const std::vector<double>& expected,
                 double tolerance, const char* message) {
    if (!check(actual.size() == static_cast<int>(expected.size()),
               "vector dimensions differ")) return false;
    const int numValues = static_cast<int>(actual.size());
    for (int i = 0; i < numValues; i++) {
        if (!checkClose(static_cast<double>(actual[i]), expected[static_cast<size_t>(i)],
                        tolerance, message)) {
            std::cerr << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

bool testFloatNondosageStandardization() {
    Population::Matrix<float> genotypes = makeMatrix<float>({{0.0, 1.0},
                                                             {1.0, 2.0},
                                                             {100000.0, 3.0}});
    const Population::Matrix<float> design = makeMatrix<float>({{1.0}, {1.0}, {1.0}});
    const Population::Matrix<float> originalDesign = design;
    const std::vector<int> include{1, 0};
    const std::vector<int> originalInclude = include;
    const std::vector<double> mu{2.0, 1.0};
    Population::Vector<float> sdSNP;
    Population::standardizeSubpopulations<float>(
        genotypes, sdSNP, design, include, mu, false, true, false);

    const Population::Matrix<float> expectedX = makeMatrix<float>({{-0.81649658, 0.0},
                                                                   {0.81649658, 0.0},
                                                                   {100000.0, 0.0}});
    if (!checkMatrix(genotypes, expectedX, 1e-6, "float non-dosage X")) return false;
    if (!checkValues(sdSNP, {1.41421356, 0.0}, 1e-6, "float non-dosage sdSNP")) return false;
    return check(include == originalInclude, "float non-dosage include changed") &&
           checkMatrix(design, originalDesign, 0.0, "float non-dosage design changed");
}

bool testFloatNondosageDesignEntries() {
    Population::Matrix<float> genotypes = makeMatrix<float>({{1.0}, {2.0}, {4.0}});
    const Population::Matrix<float> design = makeMatrix<float>({{1.0, 1.0},
                                                                {0.0, 1.0},
                                                                {-1.0, 1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{1.0};
    Population::Vector<float> sdSNP;
    Population::standardizeSubpopulations<float>(
        genotypes, sdSNP, design, include, mu, false, false, true);

    const Population::Matrix<float> expectedX = makeMatrix<float>({{-2.33333333},
                                                                   {-0.33333333},
                                                                   {1.66666667}});
    if (!checkMatrix(genotypes, expectedX, 1e-6, "float design-entry X")) return false;
    return checkValues(sdSNP, {0.5}, 0.0, "float design-entry sdSNP");
}

bool testFloatDosageMissingToZero() {
    Population::Matrix<float> genotypes = makeMatrix<float>({{0.0}, {1.0}, {100000.0}});
    const Population::Matrix<float> design = makeMatrix<float>({{1.0}, {1.0}, {1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{0.5};
    Population::Vector<float> sdSNP;
    Population::standardizeSubpopulations<float>(
        genotypes, sdSNP, design, include, mu, true, true, true);

    const Population::Matrix<float> expectedX = makeMatrix<float>({{-0.70710678},
                                                                   {0.70710678},
                                                                   {0.0}});
    if (!checkMatrix(genotypes, expectedX, 1e-6, "float dosage missing X")) return false;
    return checkValues(sdSNP, {1.4142206334409066e-05}, 1e-9,
                       "float dosage missing sdSNP");
}

bool testFloatDosageKeepMissing() {
    Population::Matrix<float> genotypes = makeMatrix<float>({{0.0}, {2.0}, {100000.0}});
    const Population::Matrix<float> design = makeMatrix<float>({{1.0}, {1.0}, {1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{1.0};
    Population::Vector<float> sdSNP;
    Population::standardizeSubpopulations<float>(
        genotypes, sdSNP, design, include, mu, true, false, false);

    const Population::Matrix<float> expectedX = makeMatrix<float>({{-1.0},
                                                                   {1.0},
                                                                   {100000.0}});
    if (!checkMatrix(genotypes, expectedX, 1e-6, "float dosage sentinel X")) return false;
    return checkValues(sdSNP, {4999900001.5}, 1e-5, "float dosage sentinel sdSNP");
}

bool testDoubleNondosageKeepMissing() {
    Population::Matrix<float> genotypes = makeMatrix<float>({{10.0, 100000.0},
                                                             {20.0, 30.0}});
    const Population::Matrix<double> design = makeMatrix<double>({{1.0}, {1.0}});
    const std::vector<int> include{1, 0};
    const std::vector<double> mu{1.5, 0.5};
    Population::Vector<double> sdSNP;
    Population::standardizeSubpopulations<double>(
        genotypes, sdSNP, design, include, mu, false, false, false);

    const Population::Matrix<float> expectedX = makeMatrix<float>({{-5.0, 100000.0},
                                                                   {5.0, 0.0}});
    if (!checkMatrix(genotypes, expectedX, 0.0, "double non-dosage sentinel X")) return false;
    return checkValues(sdSNP, {0.375, 0.375}, 0.0, "double non-dosage sentinel sdSNP");
}

bool testDoubleNondosageZeroVariance() {
    Population::Matrix<float> genotypes = makeMatrix<float>({{2.0}, {2.0}});
    const Population::Matrix<double> design = makeMatrix<double>({{1.0}, {1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{2.0};
    Population::Vector<double> sdSNP;
    Population::standardizeSubpopulations<double>(
        genotypes, sdSNP, design, include, mu, false, true, true);

    const Population::Matrix<float> expectedX = makeMatrix<float>({{0.0}, {0.0}});
    if (!checkMatrix(genotypes, expectedX, 0.0, "double zero-variance X")) return false;
    return checkValues(sdSNP, {0.0}, 0.0, "double zero-variance sdSNP");
}

bool testDoubleDosageZeroVariance() {
    Population::Matrix<float> genotypes = makeMatrix<float>({{1.0}, {1.0}, {1.0}});
    const Population::Matrix<double> design = makeMatrix<double>({{1.0}, {1.0}, {1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{1.0};
    Population::Vector<double> sdSNP;
    Population::standardizeSubpopulations<double>(
        genotypes, sdSNP, design, include, mu, true, true, true);

    const Population::Matrix<float> expectedX = makeMatrix<float>({{0.0}, {0.0}, {0.0}});
    if (!checkMatrix(genotypes, expectedX, 0.0, "double dosage zero-variance X")) return false;
    return checkValues(sdSNP, {0.0}, 0.0, "double dosage zero-variance sdSNP");
}

bool testDoubleDosageStandardization() {
    Population::Matrix<float> genotypes = makeMatrix<float>({{0.0}, {1.0}, {2.0}});
    const Population::Matrix<double> design = makeMatrix<double>({{1.0}, {1.0}, {1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{1.0};
    Population::Vector<double> sdSNP;
    Population::standardizeSubpopulations<double>(
        genotypes, sdSNP, design, include, mu, true, true, false);

    const Population::Matrix<float> expectedX = makeMatrix<float>({{-1.0}, {0.0}, {1.0}});
    if (!checkMatrix(genotypes, expectedX, 0.0, "double dosage X")) return false;
    return checkValues(sdSNP, {1.0}, 0.0, "double dosage sdSNP");
}

bool testDoubleDosageMissingToZero() {
    Population::Matrix<float> genotypes = makeMatrix<float>({{0.0, 1.0},
                                                             {1.0, 2.0},
                                                             {100000.0, 3.0}});
    const Population::Matrix<double> design = makeMatrix<double>({{1.0},
                                                                  {1.0},
                                                                  {1.0}});
    const std::vector<int> include{0, 1};
    const std::vector<double> mu{0.5, 2.0};
    Population::Vector<double> sdSNP;
    Population::standardizeSubpopulations<double>(
        genotypes, sdSNP, design, include, mu, true, false, true);

    const Population::Matrix<float> expectedX = makeMatrix<float>({{-0.5, -1.0},
                                                                   {0.5, 0.0},
                                                                   {0.0, 1.0}});
    if (!checkMatrix(genotypes, expectedX, 0.0, "double dosage missing X")) return false;
    return checkValues(sdSNP, {4999950000.375, 1.0}, 1e-6,
                       "double dosage missing sdSNP");
}

bool checkMu(const Population::MuResult& actual, const std::vector<double>& expected,
             bool expectedMissingSexOnX, const char* message) {
    if (!check(actual.missingSexOnX == expectedMissingSexOnX, message)) return false;
    if (!check(actual.mu.size() == expected.size(), "mu dimensions differ")) return false;
    for (size_t i = 0; i < expected.size(); i++) {
        if (!checkClose(actual.mu[i], expected[i], 1e-12, message)) {
            std::cerr << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

bool testMuNoncontiguousIncludeAndKeep() {
    const std::vector<int> keep{1, 3};
    const std::vector<int> include{2, 0};
    const std::vector<int> sex{0, 0, 0, 0};
    const std::vector<int> chromosomes{1, 1, 1, 1};
    const std::vector<std::vector<bool>> snp1{
        {false, false, false, false},
        {false, false, false, false},
        {false, true, false, false},
        {false, false, false, true}};
    const std::vector<std::vector<bool>> snp2{
        {false, true, false, true},
        {false, false, false, true},
        {false, true, false, true},
        {false, false, false, false}};
    const std::vector<std::vector<float>> genoDose;
    const std::vector<std::string> secondAlleles{"A", "A", "A", "A"};
    const std::vector<std::string> referenceAlleles{"G", "G", "G", "G"};
    Population::MuInput input{keep, include, sex, chromosomes, 22, false, snp1, snp2,
                              genoDose, secondAlleles, referenceAlleles, 4};
    return checkMu(Population::calculateMu(input), {1.0, 0.0, 1.5, 0.0}, false,
                   "mu noncontiguous include and keep");
}

bool testMuHardcallMissingFlipAndEmptyWeight() {
    const std::vector<int> keep{0, 1, 2};
    const std::vector<int> include{0, 1};
    const std::vector<int> sex{2, 2, 2};
    const std::vector<int> chromosomes{1, 1};
    const std::vector<std::vector<bool>> snp1{
        {true, false, true},
        {true, true, true}};
    const std::vector<std::vector<bool>> snp2{
        {false, true, true},
        {false, false, false}};
    const std::vector<std::vector<float>> genoDose;
    const std::vector<std::string> secondAlleles{"A", "A"};
    const std::vector<std::string> referenceAlleles{"A", "G"};
    Population::MuInput input{keep, include, sex, chromosomes, 22, false, snp1, snp2,
                              genoDose, secondAlleles, referenceAlleles, 2};
    return checkMu(Population::calculateMu(input), {0.5, 0.0}, false,
                   "mu hardcall missing, flip and empty weight");
}

bool testMuChromosomeXSexWeights() {
    const std::vector<int> keep{0, 1, 2};
    const std::vector<int> include{0};
    const std::vector<int> sex{1, 2, 0};
    const std::vector<int> chromosomes{23};
    const std::vector<std::vector<bool>> snp1{
        {true, false, true}};
    const std::vector<std::vector<bool>> snp2{
        {true, true, true}};
    const std::vector<std::vector<float>> genoDose;
    const std::vector<std::string> secondAlleles{"A"};
    const std::vector<std::string> referenceAlleles{"G"};
    Population::MuInput input{keep, include, sex, chromosomes, 22, false, snp1, snp2,
                              genoDose, secondAlleles, referenceAlleles, 1};
    return checkMu(Population::calculateMu(input), {1.6}, true,
                   "mu chromosome X sex weights");
}

bool testMuChromosomeXWithoutMissingSex() {
    const std::vector<int> keep{0, 1, 2};
    const std::vector<int> include{0};
    const std::vector<int> sex{2, 2, 2};
    const std::vector<int> chromosomes{23};
    const std::vector<std::vector<bool>> snp1{
        {true, false, true}};
    const std::vector<std::vector<bool>> snp2{
        {true, true, true}};
    const std::vector<std::vector<float>> genoDose;
    const std::vector<std::string> secondAlleles{"A"};
    const std::vector<std::string> referenceAlleles{"G"};
    Population::MuInput input{keep, include, sex, chromosomes, 22, false, snp1, snp2,
                              genoDose, secondAlleles, referenceAlleles, 1};
    return checkMu(Population::calculateMu(input), {1.6666666666666667}, false,
                   "mu chromosome X without missing sex");
}

bool testMuOtherChromosomeWeight() {
    const std::vector<int> keep{0, 1};
    const std::vector<int> include{0};
    const std::vector<int> sex{1, 2};
    const std::vector<int> chromosomes{24};
    const std::vector<std::vector<bool>> snp1{
        {true, false}};
    const std::vector<std::vector<bool>> snp2{
        {true, true}};
    const std::vector<std::vector<float>> genoDose;
    const std::vector<std::string> secondAlleles{"A"};
    const std::vector<std::string> referenceAlleles{"G"};
    Population::MuInput input{keep, include, sex, chromosomes, 22, false, snp1, snp2,
                              genoDose, secondAlleles, referenceAlleles, 1};
    return checkMu(Population::calculateMu(input), {1.5}, false,
                   "mu other chromosome weight");
}

bool testMuDosageMissingValues() {
    const std::vector<int> keep{0, 1, 2};
    const std::vector<int> include{0, 1, 2};
    const std::vector<int> sex{2, 2, 2};
    const std::vector<int> chromosomes{1, 1, 1};
    const std::vector<std::vector<bool>> snp1;
    const std::vector<std::vector<bool>> snp2;
    const std::vector<std::vector<float>> genoDose{
        {0.0f, 100000.0f, 0.25f},
        {1.0f, 100001.0f, 100001.0f},
        {100000.0f, 100000.0f, 1.75f}};
    const std::vector<std::string> secondAlleles;
    const std::vector<std::string> referenceAlleles;
    Population::MuInput input{keep, include, sex, chromosomes, 22, true, snp1, snp2,
                              genoDose, secondAlleles, referenceAlleles, 3};
    return checkMu(Population::calculateMu(input), {0.5, 0.0, 1.0}, false,
                   "mu dosage missing values");
}

bool testChromosomeXScaling() {
    Population::Matrix<float> genotypes = makeMatrix<float>({{2.0, 100000.0},
                                                             {6.0, 8.0},
                                                             {10.0, 12.0}});
    Population::scaleChromosomeX(genotypes, {1, 2, 0}, {0, 1, 2}, true);

    const Population::Matrix<float> expectedX = makeMatrix<float>({{1.41421356, 0.0},
                                                                   {6.0, 8.0},
                                                                   {10.0, 12.0}});
    return checkMatrix(genotypes, expectedX, 1e-6, "chromosome X scaling with missing");
}

bool testChromosomeXKeepMapping() {
    Population::Matrix<float> genotypes = makeMatrix<float>({{1.0, 100000.0},
                                                             {2.0, 3.0},
                                                             {4.0, 5.0}});
    Population::scaleChromosomeX(genotypes, {1, 2, 1}, {2, 0, 1}, false);

    const Population::Matrix<float> expectedX = makeMatrix<float>({{0.70710678, 100000.0},
                                                                   {1.41421356, 2.12132034},
                                                                   {4.0, 5.0}});
    return checkMatrix(genotypes, expectedX, 1e-6, "chromosome X keep mapping");
}

bool checkMapping(const Population::SubpopulationMapping& mapping,
                  const std::vector<std::string>& labels,
                  const std::vector<std::string>& names,
                  const char* message) {
    return check(mapping.labels == labels, message) &&
           check(mapping.names == names, message);
}

bool testNoncontiguousKeepWithUnknownIds() {
    const std::vector<std::string> familyIds{"F1", "F2", "F3", "F4"};
    const std::vector<std::string> individualIds{"I1", "I2", "I3", "I4"};
    const std::vector<int> keep{2, 0};
    const std::vector<std::string> ids{"F9:I9", "F3:I3", "F1:I1"};
    const std::vector<std::vector<std::string>> labelRows{{"ignored"}, {"gamma"}, {"alpha"}};
    return checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                        {"gamma", "alpha"}, {"alpha", "gamma"},
                        "noncontiguous keep with unknown IDs mapped incorrectly");
}

bool testDuplicateCompositeSamples() {
    const std::vector<std::string> familyIds{"F1", "F1", "F1"};
    const std::vector<std::string> individualIds{"I1", "I1", "I2"};
    const std::vector<int> keep{0, 1, 2};
    const std::vector<std::string> ids{"F1:I1", "F1:I1"};
    const std::vector<std::vector<std::string>> labelRows{{"early"}, {"late"}};
    return checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                        {"late", "", ""}, {"", "late"},
                        "duplicate composite samples did not use the first map position");
}

bool testDuplicateInputLabels() {
    const std::vector<std::string> familyIds{"F1", "F2"};
    const std::vector<std::string> individualIds{"I1", "I2"};
    const std::vector<int> keep{0, 1};
    const std::vector<std::string> ids{"F1:I1", "F2:I2", "F1:I1"};
    const std::vector<std::vector<std::string>> labelRows{{"B"}, {"A"}, {"C"}};
    return checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                        {"C", "A"}, {"A", "C"},
                        "duplicate input labels did not keep the last write");
}

bool testEmptyLabelsArePreserved() {
    const std::vector<std::string> familyIds{"F1", "F2"};
    const std::vector<std::string> individualIds{"I1", "I2"};
    const std::vector<int> keep{0, 1};
    const std::vector<std::string> ids{"F1:I1", "F2:I2"};
    const std::vector<std::vector<std::string>> labelRows{{""}, {"B"}};
    return checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                        {"", "B"}, {"", "B"},
                        "empty labels were not preserved");
}

bool testNamesAreSortedAndUnique() {
    const std::vector<std::string> familyIds{"F1", "F2", "F3"};
    const std::vector<std::string> individualIds{"I1", "I2", "I3"};
    const std::vector<int> keep{0, 1, 2};
    const std::vector<std::string> ids{"F1:I1", "F2:I2", "F3:I3"};
    const std::vector<std::vector<std::string>> labelRows{{"beta"}, {"alpha"}, {"beta"}};
    return checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                        {"beta", "alpha", "beta"}, {"alpha", "beta"},
                        "population names were not sorted and unique");
}

bool testEmptyInput() {
    const std::vector<std::string> familyIds{"F1", "F2"};
    const std::vector<std::string> individualIds{"I1", "I2"};
    const std::vector<int> keep{0, 1};
    const std::vector<std::string> ids;
    const std::vector<std::vector<std::string>> labelRows;
    if (!checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                      {"", ""}, {""}, "empty input IDs did not leave resized empty labels")) return false;
    const std::vector<int> emptyKeep;
    return checkMapping(Population::mapSubpopulations({}, {}, emptyKeep, ids, labelRows),
                        {}, {}, "empty samples produced labels or names");
}

} // namespace

int main() {
    if (!testFloatNondosageStandardization()) return 1;
    if (!testFloatNondosageDesignEntries()) return 1;
    if (!testFloatDosageMissingToZero()) return 1;
    if (!testFloatDosageKeepMissing()) return 1;
    if (!testDoubleNondosageKeepMissing()) return 1;
    if (!testDoubleNondosageZeroVariance()) return 1;
    if (!testDoubleDosageZeroVariance()) return 1;
    if (!testDoubleDosageStandardization()) return 1;
    if (!testDoubleDosageMissingToZero()) return 1;
    if (!testMuNoncontiguousIncludeAndKeep()) return 1;
    if (!testMuHardcallMissingFlipAndEmptyWeight()) return 1;
    if (!testMuChromosomeXSexWeights()) return 1;
    if (!testMuChromosomeXWithoutMissingSex()) return 1;
    if (!testMuOtherChromosomeWeight()) return 1;
    if (!testMuDosageMissingValues()) return 1;
    if (!testChromosomeXScaling()) return 1;
    if (!testChromosomeXKeepMapping()) return 1;
    if (!testNoncontiguousKeepWithUnknownIds()) return 1;
    if (!testDuplicateCompositeSamples()) return 1;
    if (!testDuplicateInputLabels()) return 1;
    if (!testEmptyLabelsArePreserved()) return 1;
    if (!testNamesAreSortedAndUnique()) return 1;
    if (!testEmptyInput()) return 1;
    return 0;
}
