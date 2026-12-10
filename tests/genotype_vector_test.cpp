#include "data/individual/BitRow.hpp"
#include "data/individual/GenotypeVector.h"

#include <Eigen/Dense>

#include <cstddef>
#include <initializer_list>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

BitRows make_bits(std::initializer_list<std::initializer_list<bool>> rows) {
    BitRows bits;
    bits.reserve(rows.size());
    for (const auto& row_bits : rows) {
        BitRow row(row_bits.size());
        std::size_t i = 0;
        for (bool bit : row_bits) row[i++] = bit;
        bits.push_back(std::move(row));
    }
    return bits;
}

bool check_vector(const Eigen::VectorXd& actual,
                  const std::vector<double>& expected,
                  const std::string& label) {
    if (!check(actual.size() == static_cast<int>(expected.size()), label + " size differs")) return false;
    for (size_t index = 0; index < expected.size(); index++) {
        if (!check(actual[index] == expected[index], label + " value differs")) return false;
    }
    return true;
}

struct Fixture {
    std::vector<int> include_{0};
    std::vector<int> keep_{0, 1, 2};
    BitRows snp1_ = make_bits({{true, false, true}});
    BitRows snp2_ = make_bits({{false, true, true}});
    std::vector<std::string> allele1_{"A"};
    std::vector<std::string> ref_a_{"A"};
    std::vector<double> mu_{0.5};

    genotype_vector::Input input() const {
        return {include_, keep_, snp1_, snp2_, allele1_, ref_a_, mu_};
    }
};

bool test_observed_orientation() {
    const Fixture fixture;
    Eigen::VectorXd genotypes;
    genotype_vector::make(fixture.input(), 0, true, false, genotypes);
    const bool plain = check_vector(genotypes, {0.5, 1.0, 2.0}, "plain genotypes");
    genotype_vector::make(fixture.input(), 0, true, true, genotypes);
    return plain && check_vector(genotypes, {0.0, 0.5, 1.5}, "centered genotypes");
}

bool test_allele_flip() {
    Fixture fixture;
    fixture.ref_a_ = {"G"};
    Eigen::VectorXd genotypes;
    genotype_vector::make(fixture.input(), 0, true, true, genotypes);
    return check_vector(genotypes, {0.0, 0.5, -0.5}, "flipped genotypes");
}

bool test_missing_uses_mu() {
    Fixture fixture;
    fixture.snp2_ = make_bits({{false, false, true}});
    Eigen::VectorXd genotypes;
    genotype_vector::make(fixture.input(), 0, true, true, genotypes);
    return check_vector(genotypes, {0.0, -0.5, 1.5}, "missing uses mu");
}

bool test_standardized() {
    const Fixture fixture;
    Eigen::VectorXd genotypes;
    genotype_vector::make_standardized(fixture.input(), 0, true, 2.0, genotypes);
    return check_vector(genotypes, {0.0, 0.25, 0.75}, "standardized genotypes");
}

bool test_standardized_missing_is_zero() {
    Fixture fixture;
    fixture.snp2_ = make_bits({{false, false, true}});
    Eigen::VectorXd genotypes;
    genotype_vector::make_standardized(fixture.input(), 0, true, 2.0, genotypes);
    return check_vector(genotypes, {0.0, -0.25, 0.75}, "standardized missing is zero");
}

bool test_no_resize_keeps_tail() {
    Fixture fixture;
    fixture.keep_ = {0, 1};
    Eigen::VectorXd genotypes(3);
    genotypes << 9.0, 9.0, 9.0;
    genotype_vector::make(fixture.input(), 0, false, false, genotypes);
    return check_vector(genotypes, {0.5, 1.0, 9.0}, "no-resize tail preserved");
}

} // namespace

int main() {
    bool ok = true;
    ok = test_observed_orientation() && ok;
    ok = test_allele_flip() && ok;
    ok = test_missing_uses_mu() && ok;
    ok = test_standardized() && ok;
    ok = test_standardized_missing_is_zero() && ok;
    ok = test_no_resize_keeps_tail() && ok;
    if (!ok) return 1;
    std::cout << "genotype_vector tests passed" << std::endl;
    return 0;
}
