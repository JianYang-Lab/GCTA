#include "data/individual/BitRow.hpp"
#include "data/individual/GenotypeMatrix.h"

#include <Eigen/Dense>

#include <cmath>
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

bool check_matrix(const Eigen::MatrixXf& actual,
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

bool check_matrix_near(const Eigen::MatrixXf& actual,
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

bool check_sd(const Eigen::VectorXd& actual,
              const std::vector<double>& expected,
              const std::string& label) {
    if (!check(actual.size() == static_cast<int>(expected.size()), label + " size differs")) return false;
    for (size_t index = 0; index < expected.size(); index++) {
        if (!check(actual[index] == expected[index], label + " value differs")) return false;
    }
    return true;
}

struct Fixture {
    std::vector<int> include_{0, 1};
    std::vector<int> keep_{0, 1};
    BitRows snp1_ = make_bits({{true, false}, {false, true}});
    BitRows snp2_ = make_bits({{false, true}, {true, true}});
    std::vector<std::vector<float>> geno_dose_;
    std::vector<std::string> allele1_{"A", "A"};
    std::vector<std::string> ref_a_{"A", "A"};
    std::vector<double> mu_{0.25, 0.25};
    std::vector<int> sex_{1, 2};
    bool dosage_ = false;

    genotype_matrix::Input input() {
        return {include_, keep_, snp1_, snp2_, geno_dose_, allele1_, ref_a_, mu_, sex_, dosage_};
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

std::pair<BitRows, BitRows> make_planes(const std::vector<std::vector<int>>& codes) {
    BitRows first;
    BitRows second;
    first.reserve(codes.size());
    second.reserve(codes.size());
    for (const std::vector<int>& marker_codes : codes) {
        BitRow first_row(marker_codes.size());
        BitRow second_row(marker_codes.size());
        for (std::size_t i = 0; i < marker_codes.size(); i++) {
            const int code = marker_codes[i];
            first_row[i] = code == 2 || code == -1;
            second_row[i] = code == 1 || code == 2;
        }
        first.push_back(std::move(first_row));
        second.push_back(std::move(second_row));
    }
    return {std::move(first), std::move(second)};
}

// 130 samples: the second word ends at 127, bits 128 and 129 are the used tail
// of the third word, and the codes at 63, 64 and 65 straddle a word boundary.
struct WordData {
    std::vector<int> include_{0, 1, 2, 3};
    std::vector<int> keep_;
    std::vector<std::vector<int>> codes_;
    BitRows snp1_;
    BitRows snp2_;
    std::vector<std::vector<float>> geno_dose_;
    std::vector<std::string> allele1_{"A", "A", "A", "A"};
    std::vector<std::string> ref_a_{"A", "G", "G", "A"};
    std::vector<double> mu_{0.25, 0.5, 0.125, 0.75};
    std::vector<int> sex_;
    bool dosage_ = false;

    genotype_matrix::Input input() {
        return {include_, keep_, snp1_, snp2_, geno_dose_, allele1_, ref_a_, mu_, sex_, dosage_};
    }
};

WordData make_word_data() {
    const std::size_t sample_count = 130;
    WordData data;
    data.codes_.push_back(make_genotype_codes(sample_count, 0));
    data.codes_.push_back(make_genotype_codes(sample_count, 1));
    data.codes_.push_back(make_genotype_codes(sample_count, 2));
    data.codes_.push_back(std::vector<int>(sample_count, -1));
    // Missing, heterozygous and both homozygous genotypes on both sides of the
    // word boundary and in the tail of the last used word.
    data.codes_[0][62] = 0;
    data.codes_[0][63] = -1;
    data.codes_[0][64] = 1;
    data.codes_[0][65] = 2;
    data.codes_[0][66] = 0;
    data.codes_[0][129] = 2;
    data.codes_[1][62] = 1;
    data.codes_[1][63] = 2;
    data.codes_[1][64] = 0;
    data.codes_[1][65] = -1;
    data.codes_[1][66] = 2;
    data.codes_[1][129] = 0;
    data.codes_[2][63] = 2;
    data.codes_[2][64] = -1;
    data.codes_[2][65] = 0;
    data.codes_[2][66] = 1;
    std::pair<BitRows, BitRows> planes = make_planes(data.codes_);
    data.snp1_ = std::move(planes.first);
    data.snp2_ = std::move(planes.second);
    data.keep_.resize(sample_count);
    for (std::size_t i = 0; i < sample_count; i++) data.keep_[i] = static_cast<int>(i);
    data.sex_.assign(sample_count, 0);
    return data;
}

float stored_call(int code, bool counted_is_reference) {
    return counted_is_reference ? static_cast<float>(code)
                                : static_cast<float>(2.0 - static_cast<double>(code));
}

float expected_make_value(int code, bool counted_is_reference, double mu, bool dominance) {
    if (code < 0) return 1e6f;
    const float call = stored_call(code, counted_is_reference);
    if (!dominance) return call;
    if (call < 0.5) return 0.0f;
    if (call < 1.5) return static_cast<float>(mu);
    return static_cast<float>(2.0 * mu - 2.0);
}

float expected_subset_value(int code, bool counted_is_reference, double mu) {
    if (code < 0) return 0.0f;
    const float call = stored_call(code, counted_is_reference);
    return static_cast<float>(static_cast<double>(call) - mu);
}

float expected_dominance_subset_value(int code, bool counted_is_reference, double mu) {
    if (code < 0) return 0.0f;
    const float call = stored_call(code, counted_is_reference);
    float value = call;
    if (value < 0.5) value = 0.0f;
    else if (value < 1.5) value = static_cast<float>(mu);
    else value = static_cast<float>(2.0 * mu - 2.0);
    return static_cast<float>(static_cast<double>(value) - (0.5 * mu * mu));
}

std::vector<std::vector<float>> expected_make_matrix(const WordData& data, bool dominance) {
    std::vector<std::vector<float>> expected(data.keep_.size());
    for (std::size_t i = 0; i < data.keep_.size(); i++) expected[i].resize(data.include_.size());
    for (std::size_t j = 0; j < data.include_.size(); j++) {
        const int marker = data.include_[j];
        const bool counted_is_reference = data.allele1_[marker] == data.ref_a_[marker];
        const double mu = data.mu_[marker];
        for (std::size_t i = 0; i < data.keep_.size(); i++) {
            const int code = data.codes_[marker][data.keep_[i]];
            expected[i][j] = expected_make_value(code, counted_is_reference, mu, dominance);
        }
    }
    return expected;
}

std::vector<std::vector<float>> expected_subset_matrix(const WordData& data,
                                                       const std::vector<int>& snp_indices,
                                                       bool dominance) {
    std::vector<std::vector<float>> expected(data.keep_.size());
    for (std::size_t i = 0; i < data.keep_.size(); i++) expected[i].resize(snp_indices.size());
    for (std::size_t j = 0; j < snp_indices.size(); j++) {
        const int marker = data.include_[snp_indices[j]];
        const bool counted_is_reference = data.allele1_[marker] == data.ref_a_[marker];
        const double mu = data.mu_[marker];
        for (std::size_t i = 0; i < data.keep_.size(); i++) {
            const int code = data.codes_[marker][data.keep_[i]];
            expected[i][j] = dominance
                                 ? expected_dominance_subset_value(code, counted_is_reference, mu)
                                 : expected_subset_value(code, counted_is_reference, mu);
        }
    }
    return expected;
}

bool test_make_word_layout() {
    WordData data = make_word_data();
    Eigen::MatrixXf genotypes;
    const bool have_mis = genotype_matrix::make(data.input(), genotypes);
    bool ok = check(have_mis, "word layout make did not report a missing value") &&
              check_matrix(genotypes, expected_make_matrix(data, false), "word layout make");
    genotype_matrix::make_dominance(data.input(), genotypes);
    return ok && check_matrix(genotypes, expected_make_matrix(data, true),
                              "word layout dominance make");
}

bool test_make_non_identity_keep() {
    WordData data = make_word_data();
    for (std::size_t i = 0; i < data.keep_.size(); i++) {
        data.keep_[i] = static_cast<int>((i * 37) % data.keep_.size());
    }
    Eigen::MatrixXf genotypes;
    const bool have_mis = genotype_matrix::make(data.input(), genotypes);
    bool ok = check(have_mis, "non-identity make did not report a missing value") &&
              check_matrix(genotypes, expected_make_matrix(data, false), "non-identity make");
    genotype_matrix::make_dominance(data.input(), genotypes);
    return ok && check_matrix(genotypes, expected_make_matrix(data, true),
                              "non-identity dominance make");
}

bool test_subset_word_layout() {
    WordData data = make_word_data();
    const std::vector<int> indices{0, 1, 2, 3};
    Eigen::MatrixXf genotypes;
    const bool made = genotype_matrix::make_subset(data.input(), indices, false, genotypes);
    bool ok = check(made, "word layout subset was not built") &&
              check_matrix(genotypes, expected_subset_matrix(data, indices, false), "word layout subset");
    genotype_matrix::make_dominance_subset(data.input(), indices, false, genotypes);
    return ok && check_matrix(genotypes, expected_subset_matrix(data, indices, true),
                              "word layout dominance subset");
}

bool test_subset_non_identity_keep() {
    WordData data = make_word_data();
    for (std::size_t i = 0; i < data.keep_.size(); i++) {
        data.keep_[i] = static_cast<int>((i * 37) % data.keep_.size());
    }
    const std::vector<int> indices{0, 1, 2, 3};
    Eigen::MatrixXf genotypes;
    const bool made = genotype_matrix::make_subset(data.input(), indices, false, genotypes);
    bool ok = check(made, "non-identity subset was not built") &&
              check_matrix(genotypes, expected_subset_matrix(data, indices, false), "non-identity subset");
    genotype_matrix::make_dominance_subset(data.input(), indices, false, genotypes);
    return ok && check_matrix(genotypes, expected_subset_matrix(data, indices, true),
                              "non-identity dominance subset");
}

bool test_make() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const bool have_mis = genotype_matrix::make(fixture.input(), genotypes);
    return check(have_mis, "missing value was not reported") &&
           check_matrix(genotypes, {{1e6f, 1.0f}, {1.0f, 2.0f}}, "make genotypes");
}

bool test_make_allele_flip() {
    Fixture fixture;
    fixture.ref_a_[1] = "G";
    Eigen::MatrixXf genotypes;
    genotype_matrix::make(fixture.input(), genotypes);
    return check_matrix(genotypes, {{1e6f, 1.0f}, {1.0f, 0.0f}}, "make flipped genotypes");
}

bool test_make_dosage_clears_rows() {
    Fixture fixture;
    fixture.keep_ = {0};
    fixture.dosage_ = true;
    fixture.geno_dose_ = {{0.5f, 1.5f}};
    Eigen::MatrixXf genotypes;
    const bool have_mis = genotype_matrix::make(fixture.input(), genotypes);
    return check(!have_mis, "dosage missing value reported") &&
           check_matrix(genotypes, {{0.5f, 1.5f}}, "make dosage values") &&
           check(fixture.geno_dose_[0].empty(), "dosage row was not cleared");
}

bool test_make_dosage_missing() {
    Fixture fixture;
    fixture.keep_ = {0};
    fixture.dosage_ = true;
    fixture.geno_dose_ = {{1e6f, 0.5f}};
    Eigen::MatrixXf genotypes;
    const bool have_mis = genotype_matrix::make(fixture.input(), genotypes);
    return check(have_mis, "dosage missing value was not reported") &&
           check_matrix(genotypes, {{1e6f, 0.5f}}, "make dosage missing");
}

bool test_make_reordered() {
    Fixture fixture;
    fixture.include_ = {1, 0};
    fixture.keep_ = {1, 0};
    fixture.ref_a_[1] = "G";
    Eigen::MatrixXf genotypes;
    const bool have_mis = genotype_matrix::make(fixture.input(), genotypes);
    return check(have_mis, "reordered missing value was not reported") &&
           check_matrix(genotypes, {{0.0f, 1.0f}, {1.0f, 1e6f}}, "make reordered genotypes");
}

bool test_make_dosage_allele_flip() {
    Fixture fixture;
    fixture.keep_ = {0};
    fixture.dosage_ = true;
    fixture.geno_dose_ = {{0.25f, 1.5f}};
    fixture.ref_a_[1] = "G";
    Eigen::MatrixXf genotypes;
    genotype_matrix::make(fixture.input(), genotypes);
    return check_matrix(genotypes, {{0.25f, 0.5f}}, "make dosage flipped") &&
           check(fixture.geno_dose_[0].empty(), "dosage row was not cleared");
}

bool test_dominance() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const bool have_mis = genotype_matrix::make_dominance(fixture.input(), genotypes);
    return check(have_mis, "dominance missing value was not reported") &&
           check_matrix(genotypes, {{1e6f, 0.25f}, {0.25f, -1.5f}}, "dominance coding");
}

bool test_dominance_observed_zero() {
    Fixture fixture;
    fixture.snp2_[0][1] = false;
    Eigen::MatrixXf genotypes;
    genotype_matrix::make_dominance(fixture.input(), genotypes);
    return check_matrix(genotypes, {{1e6f, 0.25f}, {0.0f, -1.5f}}, "dominance observed zero");
}

bool test_dominance_dosage() {
    Fixture fixture;
    fixture.keep_ = {0};
    fixture.dosage_ = true;
    fixture.geno_dose_ = {{0.25f, 1.5f}};
    Eigen::MatrixXf genotypes;
    const bool have_mis = genotype_matrix::make_dominance(fixture.input(), genotypes);
    return check(!have_mis, "dominance dosage missing value reported") &&
           check_matrix(genotypes, {{0.0f, -1.5f}}, "dominance dosage coding") &&
           check(fixture.geno_dose_[0].empty(), "dominance dosage row was not cleared");
}

bool test_dominance_reordered() {
    Fixture fixture;
    fixture.include_ = {1, 0};
    fixture.keep_ = {1, 0};
    fixture.ref_a_[1] = "G";
    Eigen::MatrixXf genotypes;
    genotype_matrix::make_dominance(fixture.input(), genotypes);
    return check_matrix(genotypes, {{0.0f, 0.25f}, {0.25f, 1e6f}}, "dominance reordered genotypes");
}

bool test_dominance_dosage_missing() {
    // A missing dosage keeps the 1e6 sentinel and is never dominance-coded.
    Fixture fixture;
    fixture.keep_ = {0};
    fixture.dosage_ = true;
    fixture.geno_dose_ = {{1e6f, 1.5f}};
    Eigen::MatrixXf genotypes;
    const bool have_mis = genotype_matrix::make_dominance(fixture.input(), genotypes);
    return check(have_mis, "dominance dosage missing value was not reported") &&
           check_matrix(genotypes, {{1e6f, -1.5f}}, "dominance dosage missing") &&
           check(fixture.geno_dose_[0].empty(), "dominance dosage row with a missing value was not cleared");
}

bool test_dominance_dosage_allele_flip() {
    // A flipped marker is complemented before the dominance coding: dosages
    // 1.75, 1.0 and 0.0 are the calls 0.25, 1.0 and 2.0.
    Fixture fixture;
    fixture.keep_ = {0};
    fixture.dosage_ = true;
    fixture.geno_dose_ = {{1.75f, 1.0f}};
    fixture.ref_a_ = {"G", "G"};
    Eigen::MatrixXf genotypes;
    genotype_matrix::make_dominance(fixture.input(), genotypes);
    bool ok = check_matrix(genotypes, {{0.0f, 0.25f}}, "dominance dosage flipped");
    fixture.include_ = {0};
    fixture.geno_dose_ = {{0.0f}};
    genotype_matrix::make_dominance(fixture.input(), genotypes);
    return ok && check_matrix(genotypes, {{-1.5f}}, "dominance dosage flipped homozygote");
}

bool test_make_empty() {
    // An empty dimension leaves the matrix with the requested shape, and a
    // single individual reads only its own calls.
    Fixture fixture;
    fixture.keep_.clear();
    Eigen::MatrixXf genotypes(3, 3);
    bool ok = check(!genotype_matrix::make(fixture.input(), genotypes), "make without individuals reported a missing value") &&
              check_matrix(genotypes, {}, "make without individuals");
    fixture.keep_ = {0, 1};
    fixture.include_.clear();
    ok = check(!genotype_matrix::make(fixture.input(), genotypes), "make without markers reported a missing value") && ok &&
         check_matrix(genotypes, {{}, {}}, "make without markers");
    fixture.include_ = {0, 1};
    fixture.keep_ = {1};
    return ok && check(!genotype_matrix::make(fixture.input(), genotypes), "single-individual make reported a missing value") &&
           check_matrix(genotypes, {{1.0f, 2.0f}}, "single-individual make");
}

bool test_make_dosage_empty() {
    // Dosage rows are indexed by sample: without a marker nothing is read,
    // and without an individual no row is touched at all.
    Fixture fixture;
    fixture.include_.clear();
    fixture.dosage_ = true;
    fixture.geno_dose_ = {{0.5f, 1.5f}, {0.0f, 2.0f}};
    Eigen::MatrixXf genotypes(3, 3);
    bool ok = check(!genotype_matrix::make(fixture.input(), genotypes), "dosage make without markers reported a missing value") &&
              check_matrix(genotypes, {{}, {}}, "dosage make without markers");
    fixture.geno_dose_ = {{0.5f, 1.5f}, {0.0f, 2.0f}};
    fixture.keep_.clear();
    ok = check(!genotype_matrix::make(fixture.input(), genotypes), "dosage make without individuals reported a missing value") &&
         ok && check_matrix(genotypes, {}, "dosage make without individuals") &&
         check(!fixture.geno_dose_[0].empty() && !fixture.geno_dose_[1].empty(), "dosage rows were cleared without individuals");
    fixture.include_ = {0, 1};
    fixture.keep_ = {1};
    ok = check(!genotype_matrix::make(fixture.input(), genotypes), "single-individual dosage make reported a missing value") && ok &&
         check_matrix(genotypes, {{0.0f, 2.0f}}, "single-individual dosage make");
    return ok && check(fixture.geno_dose_[1].empty(), "single-individual dosage row was not cleared") &&
           check(!fixture.geno_dose_[0].empty(), "unread dosage row was wiped");
}

bool test_dominance_empty() {
    // The dominance coding takes the same empty shapes as make.
    Fixture fixture;
    fixture.keep_.clear();
    Eigen::MatrixXf genotypes(3, 3);
    bool ok = check(!genotype_matrix::make_dominance(fixture.input(), genotypes), "dominance without individuals reported a missing value") &&
              check_matrix(genotypes, {}, "dominance without individuals");
    fixture.keep_ = {0, 1};
    fixture.include_.clear();
    ok = check(!genotype_matrix::make_dominance(fixture.input(), genotypes), "dominance without markers reported a missing value") && ok &&
         check_matrix(genotypes, {{}, {}}, "dominance without markers");
    fixture.include_ = {0, 1};
    fixture.keep_ = {1};
    return ok && check(!genotype_matrix::make_dominance(fixture.input(), genotypes), "single-individual dominance reported a missing value") &&
           check_matrix(genotypes, {{0.25f, -1.5f}}, "single-individual dominance");
}

bool test_make_dosage_non_prefix_keep() {
    // keep_ = {2, 0} over three stored rows: the rows are read out of order
    // and row 1 is never read, so it must survive while rows 0 and 2 are
    // cleared.
    Fixture fixture;
    fixture.keep_ = {2, 0};
    fixture.dosage_ = true;
    fixture.geno_dose_ = {{0.0f, 2.0f}, {9.0f, 9.0f}, {0.5f, 1.5f}};
    Eigen::MatrixXf genotypes;
    const bool have_mis = genotype_matrix::make(fixture.input(), genotypes);
    return check(!have_mis, "non-prefix dosage make reported a missing value") &&
           check_matrix(genotypes, {{0.5f, 1.5f}, {0.0f, 2.0f}}, "non-prefix dosage make") &&
           check(fixture.geno_dose_[2].empty() && fixture.geno_dose_[0].empty(), "read dosage rows were not cleared") &&
           check(!fixture.geno_dose_[1].empty() && fixture.geno_dose_[1][1] == 9.0f, "unread dosage row was wiped");
}

bool test_dominance_dosage_non_prefix_keep() {
    // The dominance builder clears the same rows it read, with the missing
    // call of a read row left as the sentinel.
    Fixture fixture;
    fixture.keep_ = {2, 0};
    fixture.dosage_ = true;
    fixture.geno_dose_ = {{0.0f, 2.0f}, {9.0f, 9.0f}, {1e6f, 1.5f}};
    Eigen::MatrixXf genotypes;
    const bool have_mis = genotype_matrix::make_dominance(fixture.input(), genotypes);
    return check(have_mis, "non-prefix dominance dosage missing value was not reported") &&
           check_matrix(genotypes, {{1e6f, -1.5f}, {0.0f, -1.5f}}, "non-prefix dominance dosage") &&
           check(fixture.geno_dose_[2].empty() && fixture.geno_dose_[0].empty(), "read dominance dosage rows were not cleared") &&
           check(!fixture.geno_dose_[1].empty() && fixture.geno_dose_[1][0] == 9.0f, "unread dominance dosage row was wiped");
}

bool test_standardize_empty() {
    // The scales take the shape of the request, and a single individual is
    // centered on mu like any other.
    Fixture fixture;
    fixture.keep_.clear();
    Eigen::MatrixXf genotypes(0, 2);
    Eigen::VectorXd sd(5);
    genotype_matrix::standardize(fixture.input(), genotypes, sd, false, true);
    const double scale = std::sqrt(1.0 / (0.25 * (1.0 - 0.5 * 0.25)));
    bool ok = check_sd(sd, {scale, scale}, "standardize without individuals") &&
              check_matrix(genotypes, {}, "standardize without individuals");
    fixture.keep_ = {0, 1};
    fixture.include_.clear();
    genotypes.resize(2, 0);
    genotype_matrix::standardize(fixture.input(), genotypes, sd, false, true);
    ok = check_sd(sd, {}, "standardize without markers") && ok &&
         check_matrix(genotypes, {{}, {}}, "standardize without markers");
    fixture.include_ = {0};
    fixture.keep_ = {1};
    Eigen::MatrixXf single(1, 1);
    single << 2.0f;
    genotype_matrix::standardize(fixture.input(), single, sd, false, true);
    return ok && check_sd(sd, {scale}, "single-individual standardize sd") &&
           check_matrix_near(single, {{(2.0 - 0.25) * scale}}, 1e-6, "single-individual standardize values");
}

bool test_standardize_dosage_empty() {
    // With dosages the variance comes from the data: the squared deviations of
    // an empty column sum to zero, so the scale is zero.
    Fixture fixture;
    fixture.include_ = {0};
    fixture.keep_.clear();
    fixture.dosage_ = true;
    fixture.mu_ = {1.0, 1.0};
    Eigen::MatrixXf genotypes(0, 1);
    Eigen::VectorXd sd(1);
    sd << -3.5;
    genotype_matrix::standardize(fixture.input(), genotypes, sd, false, true);
    bool ok = check_sd(sd, {0.0}, "standardize dosage without individuals") &&
              check_matrix(genotypes, {}, "standardize dosage without individuals");
    genotype_matrix::standardize(fixture.input(), genotypes, sd, false, false);
    ok = check_sd(sd, {0.0}, "unscaled standardize dosage without individuals") && ok;
    fixture.include_.clear();
    genotype_matrix::standardize(fixture.input(), genotypes, sd, true, true);
    return ok && check_sd(sd, {}, "standardize dosage without markers");
}

} // namespace

bool test_standardize() {
    Fixture fixture;
    Eigen::MatrixXf genotypes(2, 2);
    genotypes << 1.0f, 2.0f, 0.0f, 1.0f;
    Eigen::VectorXd sd;
    genotype_matrix::standardize(fixture.input(), genotypes, sd, false, true);
    const double scale = std::sqrt(1.0 / (0.25 * (1.0 - 0.5 * 0.25)));
    bool ok = check_sd(sd, {scale, scale}, "standardize sd") &&
              check_matrix_near(genotypes, {{(1.0 - 0.25) * scale, (2.0 - 0.25) * scale}, {(0.0 - 0.25) * scale, (1.0 - 0.25) * scale}}, 1e-5,
                                "standardize values");
    genotypes << 1.0f, 2.0f, 0.0f, 1.0f;
    genotype_matrix::standardize(fixture.input(), genotypes, sd, false, false);
    return ok && check_matrix_near(genotypes, {{0.75, 1.75}, {-0.25, 0.75}}, 1e-6,
                                   "standardize unscaled");
}

bool test_standardize_dosage() {
    Fixture fixture;
    fixture.include_ = {0};
    fixture.dosage_ = true;
    fixture.mu_ = {1.0, 1.0};
    Eigen::MatrixXf genotypes(2, 1);
    genotypes << 0.5f, 1.5f;
    Eigen::VectorXd sd;
    genotype_matrix::standardize(fixture.input(), genotypes, sd, false, true);
    const double scale = std::sqrt(1.0 / 0.5);
    return check_sd(sd, {scale}, "standardize dosage sd") &&
           check_matrix_near(genotypes, {{-0.5 * scale}, {0.5 * scale}}, 1e-6,
                             "standardize dosage values");
}

bool test_standardize_missing_values() {
    Fixture fixture;
    const double scale = std::sqrt(1.0 / (0.25 * (1.0 - 0.5 * 0.25)));
    Eigen::MatrixXf genotypes(2, 2);
    genotypes << 1e6f, 2.0f, 0.0f, 1e6f;
    Eigen::VectorXd sd;
    genotype_matrix::standardize(fixture.input(), genotypes, sd, false, true);
    bool ok = check_matrix_near(genotypes, {{1e6, 1.75 * scale}, {-0.25 * scale, 1e6}}, 1e-5,
                                "standardize keeps a missing value");
    genotypes << 1e6f, 2.0f, 0.0f, 1e6f;
    genotype_matrix::standardize(fixture.input(), genotypes, sd, true, true);
    return ok && check_matrix_near(genotypes, {{0.0, 1.75 * scale}, {-0.25 * scale, 0.0}}, 1e-5,
                                   "standardize scaled missing values");
}

bool test_scale_xchr() {
    Fixture fixture;
    Eigen::MatrixXf genotypes(2, 2);
    genotypes << 1.0f, 1e6f, 0.0f, 1.0f;
    Eigen::VectorXd sd;
    genotype_matrix::standardize(fixture.input(), genotypes, sd, true, false);
    genotype_matrix::scale_xchr(fixture.input(), genotypes, true);
    const double scale = std::sqrt(0.5);
    return check_matrix_near(genotypes, {{(1.0 - 0.25) * scale, 0.0}, {-0.25, 0.75}}, 1e-6,
                             "xchr scaling");
}

bool test_scale_xchr_missing_values() {
    Fixture fixture;
    Eigen::MatrixXf genotypes(2, 2);
    genotypes << 1e6f, 1.0f, 1e6f, 1.0f;
    genotype_matrix::scale_xchr(fixture.input(), genotypes, false);
    bool ok = check_matrix_near(genotypes, {{1e6, std::sqrt(0.5)}, {1e6, 1.0}}, 1e-6,
                                "xchr keeps a missing value");
    genotypes << 1e6f, 1.0f, 1e6f, 1.0f;
    genotype_matrix::scale_xchr(fixture.input(), genotypes, true);
    // Only the male row is touched; the missing value of the other row stays.
    return ok && check_matrix_near(genotypes, {{0.0, std::sqrt(0.5)}, {1e6, 1.0}}, 1e-6,
                                   "xchr missing values as zero");
}

bool test_standardize_dominance() {
    Fixture fixture;
    Eigen::MatrixXf genotypes(2, 2);
    genotypes << 1.0f, 2.0f, 0.0f, 1e6f;
    Eigen::VectorXd sd;
    genotype_matrix::standardize_dominance(fixture.input(), genotypes, sd, true, true);
    const double scale = 1.0 / (0.25 * (1.0 - 0.5 * 0.25));
    const double psq = 0.5 * 0.25 * 0.25;
    bool ok = check_sd(sd, {scale, scale}, "dominance sd") &&
              check_matrix_near(genotypes, {{(1.0 - psq) * scale, (2.0 - psq) * scale}, {(0.0 - psq) * scale, 0.0}}, 1e-5,
                                "dominance standardized");
    genotypes << 1.0f, 2.0f, 0.0f, 1e6f;
    genotype_matrix::standardize_dominance(fixture.input(), genotypes, sd, true, false);
    return ok && check_sd(sd, {0.21875 * 0.21875, 0.21875 * 0.21875}, "dominance unscaled sd") &&
           check_matrix_near(genotypes, {{1.0 - psq, 2.0 - psq}, {0.0 - psq, 0.0}}, 1e-6,
                             "dominance unscaled values");
}

bool test_standardize_dominance_dosage() {
    // The variance starts from zero whatever sd_snp held before: the caller
    // passes an empty vector, and resize alone leaves the new coefficients
    // uninitialised. Centered values of -0.5 and 0.5 give a variance of 0.5
    // and therefore a scale of 2.
    Fixture fixture;
    fixture.include_ = {0};
    fixture.dosage_ = true;
    fixture.mu_ = {1.0, 1.0};
    Eigen::MatrixXf genotypes(2, 1);
    genotypes << 0.5f, 1.5f;
    Eigen::VectorXd sd(1);
    sd << 1.0;
    genotype_matrix::standardize_dominance(fixture.input(), genotypes, sd, false, true);
    bool ok = check_sd(sd, {2.0}, "dominance dosage sd") &&
              check_matrix_near(genotypes, {{0.0}, {2.0}}, 1e-6, "dominance dosage values");
    genotypes << 0.5f, 1.5f;
    sd << -3.5;
    genotype_matrix::standardize_dominance(fixture.input(), genotypes, sd, false, true);
    return ok && check_sd(sd, {2.0}, "dominance dosage sd ignores the previous content") &&
           check_matrix_near(genotypes, {{0.0}, {2.0}}, 1e-6, "dominance dosage values on reuse");
}

bool test_subset() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const std::vector<int> indices{0, 1};
    const bool made = genotype_matrix::make_subset(fixture.input(), indices, false, genotypes);
    return check(made, "subset was not built") &&
           check_matrix_near(genotypes, {{0.0, 0.75}, {0.75, 1.75}}, 1e-6, "subset values");
}

bool test_subset_scaled() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const std::vector<int> indices{0, 1};
    genotype_matrix::make_subset(fixture.input(), indices, true, genotypes);
    const double scale = std::sqrt(1.0 / (0.25 * (1.0 - 0.5 * 0.25)));
    return check_matrix_near(genotypes, {{0.0, 0.75 * scale}, {0.75 * scale, 1.75 * scale}},
                             1e-5, "scaled subset values");
}

bool test_subset_empty() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const bool made = genotype_matrix::make_subset(fixture.input(), {}, false, genotypes);
    return check(!made, "empty subset was accepted");
}

bool test_dominance_subset() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const std::vector<int> indices{0, 1};
    const bool made = genotype_matrix::make_dominance_subset(fixture.input(), indices, false, genotypes);
    return check(made, "dominance subset was not built") &&
           check_matrix_near(genotypes, {{0.0, 0.21875}, {0.21875, -1.53125}}, 1e-6,
                             "dominance subset values");
}

bool test_dominance_subset_scaled() {
    Fixture fixture;
    Eigen::MatrixXf genotypes;
    const std::vector<int> indices{0, 1};
    genotype_matrix::make_dominance_subset(fixture.input(), indices, true, genotypes);
    const double scale = 1.0 / (0.25 * (1.0 - 0.5 * 0.25));
    return check_matrix_near(genotypes, {{0.0, 0.21875 * scale}, {0.21875 * scale, -1.53125 * scale}},
                             1e-5, "scaled dominance subset values");
}

int main() {
    bool ok = true;
    ok = test_make() && ok;
    ok = test_make_allele_flip() && ok;
    ok = test_make_dosage_clears_rows() && ok;
    ok = test_make_dosage_missing() && ok;
    ok = test_make_reordered() && ok;
    ok = test_make_dosage_allele_flip() && ok;
    ok = test_dominance() && ok;
    ok = test_dominance_observed_zero() && ok;
    ok = test_dominance_dosage() && ok;
    ok = test_dominance_reordered() && ok;
    ok = test_dominance_dosage_missing() && ok;
    ok = test_dominance_dosage_allele_flip() && ok;
    ok = test_make_empty() && ok;
    ok = test_make_dosage_empty() && ok;
    ok = test_dominance_empty() && ok;
    ok = test_make_dosage_non_prefix_keep() && ok;
    ok = test_dominance_dosage_non_prefix_keep() && ok;
    ok = test_standardize_empty() && ok;
    ok = test_standardize_dosage_empty() && ok;
    ok = test_standardize() && ok;
    ok = test_standardize_dosage() && ok;
    ok = test_standardize_missing_values() && ok;
    ok = test_scale_xchr() && ok;
    ok = test_scale_xchr_missing_values() && ok;
    ok = test_standardize_dominance() && ok;
    ok = test_standardize_dominance_dosage() && ok;
    ok = test_subset() && ok;
    ok = test_subset_scaled() && ok;
    ok = test_subset_empty() && ok;
    ok = test_dominance_subset() && ok;
    ok = test_dominance_subset_scaled() && ok;
    ok = test_make_word_layout() && ok;
    ok = test_make_non_identity_keep() && ok;
    ok = test_subset_word_layout() && ok;
    ok = test_subset_non_identity_keep() && ok;
    if (!ok) return 1;
    std::cout << "genotype_matrix tests passed" << std::endl;
    return 0;
}
