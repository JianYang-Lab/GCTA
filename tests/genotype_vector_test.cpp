#include "individual/GenotypeVector.h"

#include <Eigen/Dense>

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

bool checkVector(const Eigen::VectorXd& actual,
                 const std::vector<double>& expected,
                 const std::string& label) {
    if (!check(actual.size() == static_cast<int>(expected.size()), label + " size differs")) return false;
    for (size_t index = 0; index < expected.size(); index++) {
        if (!check(actual[index] == expected[index], label + " value differs")) return false;
    }
    return true;
}

struct Fixture {
    std::vector<int> include{0};
    std::vector<int> keep{0, 1, 2};
    std::vector<std::vector<bool>> snp1{{true, false, true}};
    std::vector<std::vector<bool>> snp2{{false, true, true}};
    std::vector<std::string> allele1{"A"};
    std::vector<std::string> refA{"A"};
    std::vector<double> mu{0.5};

    GenotypeVector::Input input() const {
        return {include, keep, snp1, snp2, allele1, refA, mu};
    }
};

bool testObservedOrientation() {
    const Fixture fixture;
    Eigen::VectorXd genotypes;
    GenotypeVector::make(fixture.input(), 0, true, false, genotypes);
    const bool plain = checkVector(genotypes, {0.5, 1.0, 2.0}, "plain genotypes");
    GenotypeVector::make(fixture.input(), 0, true, true, genotypes);
    return plain && checkVector(genotypes, {0.0, 0.5, 1.5}, "centered genotypes");
}

bool testAlleleFlip() {
    Fixture fixture;
    fixture.refA = {"G"};
    Eigen::VectorXd genotypes;
    GenotypeVector::make(fixture.input(), 0, true, true, genotypes);
    return checkVector(genotypes, {0.0, 0.5, -0.5}, "flipped genotypes");
}

bool testMissingUsesMu() {
    Fixture fixture;
    fixture.snp2 = {{false, false, true}};
    Eigen::VectorXd genotypes;
    GenotypeVector::make(fixture.input(), 0, true, true, genotypes);
    return checkVector(genotypes, {0.0, -0.5, 1.5}, "missing uses mu");
}

bool testStandardized() {
    const Fixture fixture;
    Eigen::VectorXd genotypes;
    GenotypeVector::makeStandardized(fixture.input(), 0, true, 2.0, genotypes);
    return checkVector(genotypes, {0.0, 0.25, 0.75}, "standardized genotypes");
}

bool testStandardizedMissingIsZero() {
    Fixture fixture;
    fixture.snp2 = {{false, false, true}};
    Eigen::VectorXd genotypes;
    GenotypeVector::makeStandardized(fixture.input(), 0, true, 2.0, genotypes);
    return checkVector(genotypes, {0.0, -0.25, 0.75}, "standardized missing is zero");
}

bool testNoResizeKeepsTail() {
    Fixture fixture;
    fixture.keep = {0, 1};
    Eigen::VectorXd genotypes(3);
    genotypes << 9.0, 9.0, 9.0;
    GenotypeVector::make(fixture.input(), 0, false, false, genotypes);
    return checkVector(genotypes, {0.5, 1.0, 9.0}, "no-resize tail preserved");
}

} // namespace

int main() {
    bool ok = true;
    ok = testObservedOrientation() && ok;
    ok = testAlleleFlip() && ok;
    ok = testMissingUsesMu() && ok;
    ok = testStandardized() && ok;
    ok = testStandardizedMissingIsZero() && ok;
    ok = testNoResizeKeepsTail() && ok;
    if (!ok) return 1;
    std::cout << "genotype_vector tests passed" << std::endl;
    return 0;
}
