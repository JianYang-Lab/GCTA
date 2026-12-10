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

// Genotype codes of one marker: -1 is missing and 0, 1, 2 are the hard calls.
std::vector<int> make_genotype_codes(std::size_t size, int shift) {
    std::vector<int> codes(size);
    for (std::size_t i = 0; i < size; i++) {
        codes[i] = static_cast<int>((i + static_cast<std::size_t>(shift)) % 4) - 1;
    }
    return codes;
}

std::pair<BitRows, BitRows> make_planes(const std::vector<int>& codes) {
    BitRow first(codes.size());
    BitRow second(codes.size());
    for (std::size_t i = 0; i < codes.size(); i++) {
        first[i] = codes[i] == 2 || codes[i] == -1;
        second[i] = codes[i] == 1 || codes[i] == 2;
    }
    BitRows first_rows;
    BitRows second_rows;
    first_rows.push_back(std::move(first));
    second_rows.push_back(std::move(second));
    return {std::move(first_rows), std::move(second_rows)};
}

// 130 samples: bits 128 and 129 are the used tail of the last word and the
// codes at 63, 64 and 65 straddle the first word boundary.
struct VectorData {
    std::vector<int> include_{0};
    std::vector<int> keep_;
    std::vector<int> codes_;
    BitRows snp1_;
    BitRows snp2_;
    std::vector<std::string> allele1_{"A"};
    std::vector<std::string> ref_a_{"A"};
    std::vector<double> mu_{0.25};

    genotype_vector::Input input() const {
        return {include_, keep_, snp1_, snp2_, allele1_, ref_a_, mu_};
    }
};

VectorData make_vector_data(std::size_t sample_count, bool counted_is_reference) {
    VectorData data;
    data.codes_ = make_genotype_codes(sample_count, 0);
    data.codes_[62] = 0;
    data.codes_[63] = -1;
    data.codes_[64] = 1;
    data.codes_[65] = 2;
    data.codes_[66] = 0;
    data.codes_[129] = 2;
    std::pair<BitRows, BitRows> planes = make_planes(data.codes_);
    data.snp1_ = std::move(planes.first);
    data.snp2_ = std::move(planes.second);
    data.keep_.resize(sample_count);
    for (std::size_t i = 0; i < sample_count; i++) data.keep_[i] = static_cast<int>(i);
    if (!counted_is_reference) data.ref_a_[0] = "G";
    return data;
}

std::vector<double> expected_vector(const VectorData& data, bool minus2p, bool standardized,
                                    double snp_std) {
    std::vector<double> expected(data.keep_.size(), 0.0);
    const bool counted_is_reference = data.allele1_[0] == data.ref_a_[0];
    for (std::size_t i = 0; i < data.keep_.size(); i++) {
        const int code = data.codes_[data.keep_[i]];
        if (code < 0) {
            expected[i] = data.mu_[0];
        } else if (counted_is_reference) {
            expected[i] = code;
        } else {
            expected[i] = 2.0 - static_cast<double>(code);
        }
        if (minus2p || standardized) expected[i] -= data.mu_[0];
        if (standardized) expected[i] /= snp_std;
    }
    return expected;
}

bool check_vector_functions(const VectorData& data, bool minus2p, const std::string& label) {
    Eigen::VectorXd genotypes;
    genotype_vector::make(data.input(), 0, true, minus2p, genotypes);
    bool ok = check_vector(genotypes, expected_vector(data, minus2p, false, 0.0), label + " make");
    genotype_vector::make_standardized(data.input(), 0, true, 2.0, genotypes);
    return ok && check_vector(genotypes, expected_vector(data, false, true, 2.0),
                              label + " standardized");
}

bool test_word_layout() {
    bool ok = check_vector_functions(make_vector_data(130, true), false, "counted word layout") &&
              check_vector_functions(make_vector_data(130, true), true, "counted centered word layout");
    ok = check_vector_functions(make_vector_data(130, false), false, "flipped word layout") && ok;
    return ok && check_vector_functions(make_vector_data(130, false), true, "flipped centered word layout");
}

bool test_non_identity_keep() {
    VectorData data = make_vector_data(130, true);
    for (std::size_t i = 0; i < data.keep_.size(); i++) {
        data.keep_[i] = static_cast<int>((i * 37) % data.keep_.size());
    }
    bool ok = check_vector_functions(data, false, "non-identity counted") &&
              check_vector_functions(data, true, "non-identity centered");
    data.ref_a_[0] = "G";
    ok = check_vector_functions(data, false, "non-identity flipped") && ok;
    return ok && check_vector_functions(data, true, "non-identity flipped centered");
}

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
    ok = test_word_layout() && ok;
    ok = test_non_identity_keep() && ok;
    if (!ok) return 1;
    std::cout << "genotype_vector tests passed" << std::endl;
    return 0;
}
