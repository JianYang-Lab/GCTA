#include "data/GenotypeMatrix.h"

#include <Eigen/Dense>

#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string &message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool checkMatrix(const Eigen::MatrixXf &actual,
                 const std::vector<std::vector<float>> &expected,
                 const std::string &label) {
    if(!check(actual.rows() == static_cast<int>(expected.size()), label + " row count differs")) return false;
    for (size_t row = 0; row < expected.size(); row++) {
        if(!check(actual.cols() == static_cast<int>(expected[row].size()), label + " column count differs")) return false;
        for (size_t col = 0; col < expected[row].size(); col++) {
            if(!check(actual(row, col) == expected[row][col], label + " value differs")) return false;
        }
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
    bool dosage = false;

    GenotypeMatrix::Input input() {
        return {include, keep, snp1, snp2, genoDose, allele1, refA, mu, dosage};
    }
};

bool testMake() {
    Fixture fixture;
    Eigen::MatrixXf X;
    const bool have_mis = GenotypeMatrix::make(fixture.input(), X);
    return check(have_mis, "missing value was not reported") &&
        checkMatrix(X, {{1e6f, 1.0f}, {1.0f, 2.0f}}, "make genotypes");
}

bool testMakeAlleleFlip() {
    Fixture fixture;
    fixture.refA[1] = "G";
    Eigen::MatrixXf X;
    GenotypeMatrix::make(fixture.input(), X);
    return checkMatrix(X, {{1e6f, 1.0f}, {1.0f, 0.0f}}, "make flipped genotypes");
}

bool testMakeDosageClearsRows() {
    Fixture fixture;
    fixture.keep = {0};
    fixture.dosage = true;
    fixture.genoDose = {{0.5f, 1.5f}};
    Eigen::MatrixXf X;
    const bool have_mis = GenotypeMatrix::make(fixture.input(), X);
    return check(!have_mis, "dosage missing value reported") &&
        checkMatrix(X, {{0.5f, 1.5f}}, "make dosage values") &&
        check(fixture.genoDose[0].empty(), "dosage row was not cleared");
}

bool testMakeDosageMissing() {
    Fixture fixture;
    fixture.keep = {0};
    fixture.dosage = true;
    fixture.genoDose = {{1e6f, 0.5f}};
    Eigen::MatrixXf X;
    const bool have_mis = GenotypeMatrix::make(fixture.input(), X);
    return check(have_mis, "dosage missing value was not reported") &&
        checkMatrix(X, {{1e6f, 0.5f}}, "make dosage missing");
}

bool testDominance() {
    Fixture fixture;
    Eigen::MatrixXf X;
    const bool have_mis = GenotypeMatrix::makeDominance(fixture.input(), X);
    return check(have_mis, "dominance missing value was not reported") &&
        checkMatrix(X, {{1e6f, 0.25f}, {0.25f, -1.5f}}, "dominance coding");
}

bool testDominanceObservedZero() {
    Fixture fixture;
    fixture.snp2[0][1] = false;
    Eigen::MatrixXf X;
    GenotypeMatrix::makeDominance(fixture.input(), X);
    return checkMatrix(X, {{1e6f, 0.25f}, {0.0f, -1.5f}}, "dominance observed zero");
}

bool testDominanceDosage() {
    Fixture fixture;
    fixture.keep = {0};
    fixture.dosage = true;
    fixture.genoDose = {{0.25f, 1.5f}};
    Eigen::MatrixXf X;
    const bool have_mis = GenotypeMatrix::makeDominance(fixture.input(), X);
    return check(!have_mis, "dominance dosage missing value reported") &&
        checkMatrix(X, {{0.0f, -1.5f}}, "dominance dosage coding") &&
        check(fixture.genoDose[0].empty(), "dominance dosage row was not cleared");
}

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
    if(!ok) return 1;
    std::cout << "genotype_matrix tests passed" << std::endl;
    return 0;
}
