#include "individual/GenotypeMatrix.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool checkMatrix(const Eigen::MatrixXf& actual,
                 const std::vector<std::vector<float>>& expected,
                 const std::string& label) {
    if (!check(actual.rows() == static_cast<int>(expected.size()), label + " row count differs")) return false;
    for (size_t row = 0; row < expected.size(); row++) {
        if (!check(actual.cols() == static_cast<int>(expected[row].size()), label + " column count differs")) return false;
        for (size_t col = 0; col < expected[row].size(); col++) {
            if (!check(actual(row, col) == expected[row][col], label + " value differs")) return false;
        }
    }
    return true;
}

bool checkMatrixNear(const Eigen::MatrixXf& actual,
                     const std::vector<std::vector<double>>& expected,
                     double tolerance, const std::string& label) {
    if (!check(actual.rows() == static_cast<int>(expected.size()), label + " row count differs")) return false;
    for (size_t row = 0; row < expected.size(); row++) {
        if (!check(actual.cols() == static_cast<int>(expected[row].size()), label + " column count differs")) return false;
        for (size_t col = 0; col < expected[row].size(); col++) {
            if (!check(std::abs(actual(row, col) - expected[row][col]) <= tolerance,
                       label + " value differs")) return false;
        }
    }
    return true;
}

bool checkSd(const Eigen::VectorXd& actual,
             const std::vector<double>& expected,
             const std::string& label) {
    if (!check(actual.size() == static_cast<int>(expected.size()), label + " size differs")) return false;
    for (size_t index = 0; index < expected.size(); index++) {
        if (!check(actual[index] == expected[index], label + " value differs")) return false;
    }
    return true;
}

struct Fixture {
    std::vector<int> include{0, 1};
    std::vector<int> keep{0, 1};
    std::vector<std::vector<bool>> snp1{{true, false}, {false, true}};
    std::vector<std::vector<bool>> snp2{{false, true}, {true, true}};
    std::vector<std::vector<float>> genoDose;
    std::vector<std::string> allele1{"A", "A"};
    std::vector<std::string> refA{"A", "A"};
    std::vector<double> mu{0.25, 0.25};
    std::vector<int> sex{1, 2};
    bool dosage = false;

    GenotypeMatrix::Input input() {
        return {include, keep, snp1, snp2, genoDose, allele1, refA, mu, sex, dosage};
    }
};

bool testMake() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const bool have_mis = GenotypeMatrix::make(fixture.input(), genotypes);
    return check(have_mis, "missing value was not reported") &&
           checkMatrix(genotypes, {{1e6f, 1.0f}, {1.0f, 2.0f}}, "make genotypes");
}

bool testMakeAlleleFlip() {
    Fixture fixture;
    fixture.refA[1] = "G";
    Eigen::MatrixXf genotypes;
    GenotypeMatrix::make(fixture.input(), genotypes);
    return checkMatrix(genotypes, {{1e6f, 1.0f}, {1.0f, 0.0f}}, "make flipped genotypes");
}

bool testMakeDosageClearsRows() {
    Fixture fixture;
    fixture.keep = {0};
    fixture.dosage = true;
    fixture.genoDose = {{0.5f, 1.5f}};
    Eigen::MatrixXf genotypes;
    const bool have_mis = GenotypeMatrix::make(fixture.input(), genotypes);
    return check(!have_mis, "dosage missing value reported") &&
           checkMatrix(genotypes, {{0.5f, 1.5f}}, "make dosage values") &&
           check(fixture.genoDose[0].empty(), "dosage row was not cleared");
}

bool testMakeDosageMissing() {
    Fixture fixture;
    fixture.keep = {0};
    fixture.dosage = true;
    fixture.genoDose = {{1e6f, 0.5f}};
    Eigen::MatrixXf genotypes;
    const bool have_mis = GenotypeMatrix::make(fixture.input(), genotypes);
    return check(have_mis, "dosage missing value was not reported") &&
           checkMatrix(genotypes, {{1e6f, 0.5f}}, "make dosage missing");
}

bool testDominance() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const bool have_mis = GenotypeMatrix::makeDominance(fixture.input(), genotypes);
    return check(have_mis, "dominance missing value was not reported") &&
           checkMatrix(genotypes, {{1e6f, 0.25f}, {0.25f, -1.5f}}, "dominance coding");
}

bool testDominanceObservedZero() {
    Fixture fixture;
    fixture.snp2[0][1] = false;
    Eigen::MatrixXf genotypes;
    GenotypeMatrix::makeDominance(fixture.input(), genotypes);
    return checkMatrix(genotypes, {{1e6f, 0.25f}, {0.0f, -1.5f}}, "dominance observed zero");
}

bool testDominanceDosage() {
    Fixture fixture;
    fixture.keep = {0};
    fixture.dosage = true;
    fixture.genoDose = {{0.25f, 1.5f}};
    Eigen::MatrixXf genotypes;
    const bool have_mis = GenotypeMatrix::makeDominance(fixture.input(), genotypes);
    return check(!have_mis, "dominance dosage missing value reported") &&
           checkMatrix(genotypes, {{0.0f, -1.5f}}, "dominance dosage coding") &&
           check(fixture.genoDose[0].empty(), "dominance dosage row was not cleared");
}

} // namespace

bool testStandardize() {
    Fixture fixture;
    Eigen::MatrixXf genotypes(2, 2);
    genotypes << 1.0f, 2.0f, 0.0f, 1.0f;
    Eigen::VectorXd sd;
    GenotypeMatrix::standardize(fixture.input(), genotypes, sd, false, true);
    const double scale = std::sqrt(1.0 / (0.25 * (1.0 - 0.5 * 0.25)));
    bool ok = checkSd(sd, {scale, scale}, "standardize sd") &&
              checkMatrixNear(genotypes, {{(1.0 - 0.25) * scale, (2.0 - 0.25) * scale}, {(0.0 - 0.25) * scale, (1.0 - 0.25) * scale}}, 1e-5,
                              "standardize values");
    genotypes << 1.0f, 2.0f, 0.0f, 1.0f;
    GenotypeMatrix::standardize(fixture.input(), genotypes, sd, false, false);
    return ok && checkMatrixNear(genotypes, {{0.75, 1.75}, {-0.25, 0.75}}, 1e-6,
                                 "standardize unscaled");
}

bool testStandardizeDosage() {
    Fixture fixture;
    fixture.include = {0};
    fixture.dosage = true;
    fixture.mu = {1.0, 1.0};
    Eigen::MatrixXf genotypes(2, 1);
    genotypes << 0.5f, 1.5f;
    Eigen::VectorXd sd;
    GenotypeMatrix::standardize(fixture.input(), genotypes, sd, false, true);
    const double scale = std::sqrt(1.0 / 0.5);
    return checkSd(sd, {scale}, "standardize dosage sd") &&
           checkMatrixNear(genotypes, {{-0.5 * scale}, {0.5 * scale}}, 1e-6,
                           "standardize dosage values");
}

bool testScaleXchr() {
    Fixture fixture;
    Eigen::MatrixXf genotypes(2, 2);
    genotypes << 1.0f, 1e6f, 0.0f, 1.0f;
    Eigen::VectorXd sd;
    GenotypeMatrix::standardize(fixture.input(), genotypes, sd, true, false);
    GenotypeMatrix::scaleXchr(fixture.input(), genotypes, true);
    const double scale = std::sqrt(0.5);
    return checkMatrixNear(genotypes, {{(1.0 - 0.25) * scale, 0.0}, {-0.25, 0.75}}, 1e-6,
                           "xchr scaling");
}

bool testStandardizeDominance() {
    Fixture fixture;
    Eigen::MatrixXf genotypes(2, 2);
    genotypes << 1.0f, 2.0f, 0.0f, 1e6f;
    Eigen::VectorXd sd;
    GenotypeMatrix::standardizeDominance(fixture.input(), genotypes, sd, true, true);
    const double scale = 1.0 / (0.25 * (1.0 - 0.5 * 0.25));
    const double psq = 0.5 * 0.25 * 0.25;
    bool ok = checkSd(sd, {scale, scale}, "dominance sd") &&
              checkMatrixNear(genotypes, {{(1.0 - psq) * scale, (2.0 - psq) * scale}, {(0.0 - psq) * scale, 0.0}}, 1e-5,
                              "dominance standardized");
    genotypes << 1.0f, 2.0f, 0.0f, 1e6f;
    GenotypeMatrix::standardizeDominance(fixture.input(), genotypes, sd, true, false);
    return ok && checkSd(sd, {0.21875 * 0.21875, 0.21875 * 0.21875}, "dominance unscaled sd") &&
           checkMatrixNear(genotypes, {{1.0 - psq, 2.0 - psq}, {0.0 - psq, 0.0}}, 1e-6,
                           "dominance unscaled values");
}

bool testStandardizeDominanceAccumulatesSd() {
    Fixture fixture;
    fixture.include = {0};
    fixture.dosage = true;
    fixture.mu = {1.0, 1.0};
    Eigen::MatrixXf genotypes(2, 1);
    genotypes << 0.5f, 1.5f;
    Eigen::VectorXd sd(1);
    sd << 1.0;
    GenotypeMatrix::standardizeDominance(fixture.input(), genotypes, sd, false, true);
    return checkSd(sd, {2.0 / 3.0}, "dominance accumulated sd") &&
           checkMatrixNear(genotypes, {{0.0}, {2.0 / 3.0}}, 1e-6, "dominance accumulated values");
}

bool testSubset() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const std::vector<int> indices{0, 1};
    const bool made = GenotypeMatrix::makeSubset(fixture.input(), indices, false, genotypes);
    return check(made, "subset was not built") &&
           checkMatrixNear(genotypes, {{0.0, 0.75}, {0.75, 1.75}}, 1e-6, "subset values");
}

bool testSubsetScaled() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const std::vector<int> indices{0, 1};
    GenotypeMatrix::makeSubset(fixture.input(), indices, true, genotypes);
    const double scale = std::sqrt(1.0 / (0.25 * (1.0 - 0.5 * 0.25)));
    return checkMatrixNear(genotypes, {{0.0, 0.75 * scale}, {0.75 * scale, 1.75 * scale}},
                           1e-5, "scaled subset values");
}

bool testSubsetEmpty() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const bool made = GenotypeMatrix::makeSubset(fixture.input(), {}, false, genotypes);
    return check(!made, "empty subset was accepted");
}

bool testDominanceSubset() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const std::vector<int> indices{0, 1};
    const bool made = GenotypeMatrix::makeDominanceSubset(fixture.input(), indices, false, genotypes);
    return check(made, "dominance subset was not built") &&
           checkMatrixNear(genotypes, {{0.0, 0.21875}, {0.21875, -1.53125}}, 1e-6,
                           "dominance subset values");
}

bool testDominanceSubsetScaled() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const std::vector<int> indices{0, 1};
    GenotypeMatrix::makeDominanceSubset(fixture.input(), indices, true, genotypes);
    const double scale = 1.0 / (0.25 * (1.0 - 0.5 * 0.25));
    return checkMatrixNear(genotypes, {{0.0, 0.21875 * scale}, {0.21875 * scale, -1.53125 * scale}},
                           1e-5, "scaled dominance subset values");
}

int main() {
    bool ok = true;
    ok = testMake() && ok;
    ok = testMakeAlleleFlip() && ok;
    ok = testMakeDosageClearsRows() && ok;
    ok = testMakeDosageMissing() && ok;
    ok = testDominance() && ok;
    ok = testDominanceObservedZero() && ok;
    ok = testDominanceDosage() && ok;
    ok = testStandardize() && ok;
    ok = testStandardizeDosage() && ok;
    ok = testScaleXchr() && ok;
    ok = testStandardizeDominance() && ok;
    ok = testStandardizeDominanceAccumulatesSd() && ok;
    ok = testSubset() && ok;
    ok = testSubsetScaled() && ok;
    ok = testSubsetEmpty() && ok;
    ok = testDominanceSubset() && ok;
    ok = testDominanceSubsetScaled() && ok;
    if (!ok) return 1;
    std::cout << "genotype_matrix tests passed" << std::endl;
    return 0;
}
