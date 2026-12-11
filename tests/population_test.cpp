#include "analysis/population/Population.h"

#include "data/individual/BitRow.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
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

template <typename Scalar>
population::Matrix<Scalar> make_matrix(std::initializer_list<std::initializer_list<double>> rows) {
    const auto row_count = static_cast<int>(rows.size());
    const int column_count = row_count == 0 ? 0 : static_cast<int>(rows.begin()->size());
    population::Matrix<Scalar> result(row_count, column_count);
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double value : values) result(row, column++) = static_cast<Scalar>(value);
        row++;
    }
    return result;
}

bool check_close(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

template <typename Scalar>
bool check_matrix(const population::Matrix<Scalar>& actual,
                  const population::Matrix<Scalar>& expected,
                  double tolerance, const char* message) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            if (!check_close(static_cast<double>(actual(i, j)),
                             static_cast<double>(expected(i, j)), tolerance, message)) {
                std::cerr << " at " << i << "," << j << std::endl;
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool check_values(const population::Vector<Scalar>& actual,
                  const std::vector<double>& expected,
                  double tolerance, const char* message) {
    if (!check(actual.size() == static_cast<int>(expected.size()),
               "vector dimensions differ")) return false;
    const int num_values = static_cast<int>(actual.size());
    for (int i = 0; i < num_values; i++) {
        if (!check_close(static_cast<double>(actual[i]), expected[static_cast<size_t>(i)],
                         tolerance, message)) {
            std::cerr << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

bool test_float_nondosage_standardization() {
    population::Matrix<float> genotypes = make_matrix<float>({{0.0, 1.0},
                                                              {1.0, 2.0},
                                                              {100000.0, 3.0}});
    const population::Matrix<float> design = make_matrix<float>({{1.0}, {1.0}, {1.0}});
    const population::Matrix<float> original_design = design;
    const std::vector<int> include{1, 0};
    const std::vector<int> original_include = include;
    const std::vector<double> mu{2.0, 1.0};
    population::Vector<float> sd_snp;
    population::standardize_subpopulations<float>(
        genotypes, sd_snp, design, include, mu, false, true, false);

    const population::Matrix<float> expected_x = make_matrix<float>({{-0.81649658, 0.0},
                                                                     {0.81649658, 0.0},
                                                                     {100000.0, 0.0}});
    if (!check_matrix(genotypes, expected_x, 1e-6, "float non-dosage X")) return false;
    if (!check_values(sd_snp, {1.41421356, 0.0}, 1e-6, "float non-dosage sdSNP")) return false;
    return check(include == original_include, "float non-dosage include changed") &&
           check_matrix(design, original_design, 0.0, "float non-dosage design changed");
}

bool test_float_nondosage_design_entries() {
    population::Matrix<float> genotypes = make_matrix<float>({{1.0}, {2.0}, {4.0}});
    const population::Matrix<float> design = make_matrix<float>({{1.0, 1.0},
                                                                 {0.0, 1.0},
                                                                 {-1.0, 1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{1.0};
    population::Vector<float> sd_snp;
    population::standardize_subpopulations<float>(
        genotypes, sd_snp, design, include, mu, false, false, true);

    const population::Matrix<float> expected_x = make_matrix<float>({{-2.33333333},
                                                                     {-0.33333333},
                                                                     {1.66666667}});
    if (!check_matrix(genotypes, expected_x, 1e-6, "float design-entry X")) return false;
    return check_values(sd_snp, {0.5}, 0.0, "float design-entry sdSNP");
}

bool test_float_dosage_missing_to_zero() {
    population::Matrix<float> genotypes = make_matrix<float>({{0.0}, {1.0}, {100000.0}});
    const population::Matrix<float> design = make_matrix<float>({{1.0}, {1.0}, {1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{0.5};
    population::Vector<float> sd_snp;
    population::standardize_subpopulations<float>(
        genotypes, sd_snp, design, include, mu, true, true, true);

    const population::Matrix<float> expected_x = make_matrix<float>({{-0.70710678},
                                                                     {0.70710678},
                                                                     {0.0}});
    if (!check_matrix(genotypes, expected_x, 1e-6, "float dosage missing X")) return false;
    return check_values(sd_snp, {1.4142206334409066e-05}, 1e-9,
                        "float dosage missing sdSNP");
}

bool test_float_dosage_keep_missing() {
    population::Matrix<float> genotypes = make_matrix<float>({{0.0}, {2.0}, {100000.0}});
    const population::Matrix<float> design = make_matrix<float>({{1.0}, {1.0}, {1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{1.0};
    population::Vector<float> sd_snp;
    population::standardize_subpopulations<float>(
        genotypes, sd_snp, design, include, mu, true, false, false);

    const population::Matrix<float> expected_x = make_matrix<float>({{-1.0},
                                                                     {1.0},
                                                                     {100000.0}});
    if (!check_matrix(genotypes, expected_x, 1e-6, "float dosage sentinel X")) return false;
    return check_values(sd_snp, {4999900001.5}, 1e-5, "float dosage sentinel sdSNP");
}

bool test_double_nondosage_keep_missing() {
    population::Matrix<float> genotypes = make_matrix<float>({{10.0, 100000.0},
                                                              {20.0, 30.0}});
    const population::Matrix<double> design = make_matrix<double>({{1.0}, {1.0}});
    const std::vector<int> include{1, 0};
    const std::vector<double> mu{1.5, 0.5};
    population::Vector<double> sd_snp;
    population::standardize_subpopulations<double>(
        genotypes, sd_snp, design, include, mu, false, false, false);

    const population::Matrix<float> expected_x = make_matrix<float>({{-5.0, 100000.0},
                                                                     {5.0, 0.0}});
    if (!check_matrix(genotypes, expected_x, 0.0, "double non-dosage sentinel X")) return false;
    return check_values(sd_snp, {0.375, 0.375}, 0.0, "double non-dosage sentinel sdSNP");
}

bool test_double_nondosage_zero_variance() {
    population::Matrix<float> genotypes = make_matrix<float>({{2.0}, {2.0}});
    const population::Matrix<double> design = make_matrix<double>({{1.0}, {1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{2.0};
    population::Vector<double> sd_snp;
    population::standardize_subpopulations<double>(
        genotypes, sd_snp, design, include, mu, false, true, true);

    const population::Matrix<float> expected_x = make_matrix<float>({{0.0}, {0.0}});
    if (!check_matrix(genotypes, expected_x, 0.0, "double zero-variance X")) return false;
    return check_values(sd_snp, {0.0}, 0.0, "double zero-variance sdSNP");
}

bool test_double_dosage_zero_variance() {
    population::Matrix<float> genotypes = make_matrix<float>({{1.0}, {1.0}, {1.0}});
    const population::Matrix<double> design = make_matrix<double>({{1.0}, {1.0}, {1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{1.0};
    population::Vector<double> sd_snp;
    population::standardize_subpopulations<double>(
        genotypes, sd_snp, design, include, mu, true, true, true);

    const population::Matrix<float> expected_x = make_matrix<float>({{0.0}, {0.0}, {0.0}});
    if (!check_matrix(genotypes, expected_x, 0.0, "double dosage zero-variance X")) return false;
    return check_values(sd_snp, {0.0}, 0.0, "double dosage zero-variance sdSNP");
}

bool test_double_dosage_standardization() {
    population::Matrix<float> genotypes = make_matrix<float>({{0.0}, {1.0}, {2.0}});
    const population::Matrix<double> design = make_matrix<double>({{1.0}, {1.0}, {1.0}});
    const std::vector<int> include{0};
    const std::vector<double> mu{1.0};
    population::Vector<double> sd_snp;
    population::standardize_subpopulations<double>(
        genotypes, sd_snp, design, include, mu, true, true, false);

    const population::Matrix<float> expected_x = make_matrix<float>({{-1.0}, {0.0}, {1.0}});
    if (!check_matrix(genotypes, expected_x, 0.0, "double dosage X")) return false;
    return check_values(sd_snp, {1.0}, 0.0, "double dosage sdSNP");
}

bool test_double_dosage_missing_to_zero() {
    population::Matrix<float> genotypes = make_matrix<float>({{0.0, 1.0},
                                                              {1.0, 2.0},
                                                              {100000.0, 3.0}});
    const population::Matrix<double> design = make_matrix<double>({{1.0},
                                                                   {1.0},
                                                                   {1.0}});
    const std::vector<int> include{0, 1};
    const std::vector<double> mu{0.5, 2.0};
    population::Vector<double> sd_snp;
    population::standardize_subpopulations<double>(
        genotypes, sd_snp, design, include, mu, true, false, true);

    const population::Matrix<float> expected_x = make_matrix<float>({{-0.5, -1.0},
                                                                     {0.5, 0.0},
                                                                     {0.0, 1.0}});
    if (!check_matrix(genotypes, expected_x, 0.0, "double dosage missing X")) return false;
    return check_values(sd_snp, {4999950000.375, 1.0}, 1e-6,
                        "double dosage missing sdSNP");
}

bool check_mu(const population::MuResult& actual, const std::vector<double>& expected,
              bool expected_missing_sex_on_x, const char* message) {
    if (!check(actual.missing_sex_on_x_ == expected_missing_sex_on_x, message)) return false;
    if (!check(actual.mu_.size() == expected.size(), "mu dimensions differ")) return false;
    for (size_t i = 0; i < expected.size(); i++) {
        if (!check_close(actual.mu_[i], expected[i], 1e-12, message)) {
            std::cerr << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

bool test_mu_noncontiguous_include_and_keep() {
    const std::vector<int> keep{1, 3};
    const std::vector<int> include{2, 0};
    const std::vector<int> sex{0, 0, 0, 0};
    const std::vector<int> chromosomes{1, 1, 1, 1};
    const BitRows snp1 = make_bits({{false, false, false, false},
                                    {false, false, false, false},
                                    {false, true, false, false},
                                    {false, false, false, true}});
    const BitRows snp2 = make_bits({{false, true, false, true},
                                    {false, false, false, true},
                                    {false, true, false, true},
                                    {false, false, false, false}});
    const std::vector<std::vector<float>> geno_dose;
    const std::vector<std::string> second_alleles{"A", "A", "A", "A"};
    const std::vector<std::string> reference_alleles{"G", "G", "G", "G"};
    population::MuInput input{keep, include, sex, chromosomes, 22, false, snp1, snp2,
                              geno_dose, second_alleles, reference_alleles, 4};
    return check_mu(population::calculate_mu(input), {1.0, 0.0, 1.5, 0.0}, false,
                    "mu noncontiguous include and keep");
}

bool test_mu_hardcall_missing_flip_and_empty_weight() {
    const std::vector<int> keep{0, 1, 2};
    const std::vector<int> include{0, 1};
    const std::vector<int> sex{2, 2, 2};
    const std::vector<int> chromosomes{1, 1};
    const BitRows snp1 = make_bits({{true, false, true},
                                    {true, true, true}});
    const BitRows snp2 = make_bits({{false, true, true},
                                    {false, false, false}});
    const std::vector<std::vector<float>> geno_dose;
    const std::vector<std::string> second_alleles{"A", "A"};
    const std::vector<std::string> reference_alleles{"A", "G"};
    population::MuInput input{keep, include, sex, chromosomes, 22, false, snp1, snp2,
                              geno_dose, second_alleles, reference_alleles, 2};
    return check_mu(population::calculate_mu(input), {0.5, 0.0}, false,
                    "mu hardcall missing, flip and empty weight");
}

bool test_mu_chromosome_x_sex_weights() {
    const std::vector<int> keep{0, 1, 2};
    const std::vector<int> include{0};
    const std::vector<int> sex{1, 2, 0};
    const std::vector<int> chromosomes{23};
    const BitRows snp1 = make_bits({{true, false, true}});
    const BitRows snp2 = make_bits({{true, true, true}});
    const std::vector<std::vector<float>> geno_dose;
    const std::vector<std::string> second_alleles{"A"};
    const std::vector<std::string> reference_alleles{"G"};
    population::MuInput input{keep, include, sex, chromosomes, 22, false, snp1, snp2,
                              geno_dose, second_alleles, reference_alleles, 1};
    return check_mu(population::calculate_mu(input), {1.6}, true,
                    "mu chromosome X sex weights");
}

bool test_mu_chromosome_x_without_missing_sex() {
    const std::vector<int> keep{0, 1, 2};
    const std::vector<int> include{0};
    const std::vector<int> sex{2, 2, 2};
    const std::vector<int> chromosomes{23};
    const BitRows snp1 = make_bits({{true, false, true}});
    const BitRows snp2 = make_bits({{true, true, true}});
    const std::vector<std::vector<float>> geno_dose;
    const std::vector<std::string> second_alleles{"A"};
    const std::vector<std::string> reference_alleles{"G"};
    population::MuInput input{keep, include, sex, chromosomes, 22, false, snp1, snp2,
                              geno_dose, second_alleles, reference_alleles, 1};
    return check_mu(population::calculate_mu(input), {1.6666666666666667}, false,
                    "mu chromosome X without missing sex");
}

bool test_mu_chromosome_x_all_male() {
    // Calls 0, 1 and 2 with every sample male: each counts half, so the
    // allele count 3 over the weight 1.5 is the mean 1 of the three calls.
    // A weight that every sample shares cancels in the mean, so this case
    // covers the all-male branch without being able to tell 0.5 from 1.0.
    const std::vector<int> keep{0, 1, 2};
    const std::vector<int> include{0};
    const std::vector<int> sex{1, 1, 1};
    const std::vector<int> chromosomes{23};
    const BitRows snp1 = make_bits({{false, false, true}});
    const BitRows snp2 = make_bits({{false, true, true}});
    const std::vector<std::vector<float>> geno_dose;
    const std::vector<std::string> second_alleles{"A"};
    const std::vector<std::string> reference_alleles{"A"};
    population::MuInput input{keep, include, sex, chromosomes, 22, false, snp1, snp2,
                              geno_dose, second_alleles, reference_alleles, 1};
    return check_mu(population::calculate_mu(input), {1.0}, false, "mu chromosome X all male");
}

bool test_mu_other_chromosome_weight() {
    const std::vector<int> keep{0, 1};
    const std::vector<int> include{0};
    const std::vector<int> sex{1, 2};
    const std::vector<int> chromosomes{24};
    const BitRows snp1 = make_bits({{true, false}});
    const BitRows snp2 = make_bits({{true, true}});
    const std::vector<std::vector<float>> geno_dose;
    const std::vector<std::string> second_alleles{"A"};
    const std::vector<std::string> reference_alleles{"G"};
    population::MuInput input{keep, include, sex, chromosomes, 22, false, snp1, snp2,
                              geno_dose, second_alleles, reference_alleles, 1};
    return check_mu(population::calculate_mu(input), {1.5}, false,
                    "mu other chromosome weight");
}

bool test_mu_dosage_missing_values() {
    const std::vector<int> keep{0, 1, 2};
    const std::vector<int> include{0, 1, 2};
    const std::vector<int> sex{2, 2, 2};
    const std::vector<int> chromosomes{1, 1, 1};
    const BitRows snp1;
    const BitRows snp2;
    const std::vector<std::vector<float>> geno_dose{
        {0.0f, 100000.0f, 0.25f},
        {1.0f, 100001.0f, 100001.0f},
        {100000.0f, 100000.0f, 1.75f}};
    const std::vector<std::string> second_alleles;
    const std::vector<std::string> reference_alleles;
    population::MuInput input{keep, include, sex, chromosomes, 22, true, snp1, snp2,
                              geno_dose, second_alleles, reference_alleles, 3};
    return check_mu(population::calculate_mu(input), {0.5, 0.0, 1.0}, false,
                    "mu dosage missing values");
}

bool check_mu_exact(const population::MuResult& actual, const std::vector<double>& expected,
                    bool expected_missing_sex_on_x, const char* message) {
    if (!check(actual.missing_sex_on_x_ == expected_missing_sex_on_x, message)) return false;
    if (!check(actual.mu_.size() == expected.size(), "mu dimensions differ")) return false;
    for (std::size_t i = 0; i < expected.size(); i++) {
        if (actual.mu_[i] != expected[i]) {
            std::cerr << message << " at position " << i << ": " << actual.mu_[i]
                      << " != " << expected[i] << std::endl;
            return false;
        }
    }
    return true;
}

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

std::vector<double> reference_mu(const std::vector<int>& keep, const std::vector<int>& include,
                                 const std::vector<int>& sex, const std::vector<int>& chromosomes,
                                 int autosome_count, const BitRows& snp1, const BitRows& snp2,
                                 const std::vector<std::string>& second_alleles,
                                 const std::vector<std::string>& reference_alleles,
                                 std::size_t snp_count) {
    std::vector<double> mu(snp_count, 0.0);
    for (int marker : include) {
        double weighted_sum = 0.0;
        double weight_sum = 0.0;
        for (std::size_t i = 0; i < keep.size(); i++) {
            const int sample = keep[i];
            double weight = 1.0;
            if (chromosomes[marker] == autosome_count + 1) {
                weight = sex[sample] == 1 ? 0.5 : 1.0;
            } else if (chromosomes[marker] > autosome_count + 1) {
                weight = 0.5;
            }
            if (!snp1[marker][sample] || snp2[marker][sample]) {
                const int value = (snp1[marker][sample] ? 1 : 0) + (snp2[marker][sample] ? 1 : 0);
                const double coded = second_alleles[marker] == reference_alleles[marker]
                                         ? 2.0 - static_cast<double>(value)
                                         : static_cast<double>(value);
                weighted_sum += weight * coded;
                weight_sum += weight;
            }
        }
        if (weight_sum > 0.0) mu[marker] = weighted_sum / weight_sum;
    }
    return mu;
}

bool check_mu_against_reference(const std::vector<int>& keep, const std::vector<int>& include,
                                const std::vector<int>& sex, const std::vector<int>& chromosomes,
                                const BitRows& snp1, const BitRows& snp2,
                                const std::vector<std::string>& second_alleles,
                                const std::vector<std::string>& reference_alleles,
                                std::size_t snp_count, bool expected_missing_sex_on_x,
                                const char* message) {
    const int autosome_count = 22;
    const std::vector<std::vector<float>> geno_dose;
    population::MuInput input{keep, include, sex, chromosomes, autosome_count, false, snp1, snp2,
                              geno_dose, second_alleles, reference_alleles, static_cast<int>(snp_count)};
    const std::vector<double> expected = reference_mu(keep, include, sex, chromosomes, autosome_count,
                                                      snp1, snp2, second_alleles, reference_alleles,
                                                      snp_count);
    return check_mu_exact(population::calculate_mu(input), expected, expected_missing_sex_on_x, message);
}

bool test_mu_word_layout() {
    const std::size_t sample_count = 70;
    std::vector<std::vector<int>> codes;
    codes.push_back(make_genotype_codes(sample_count, 0));
    codes.push_back(make_genotype_codes(sample_count, 1));
    codes.push_back(make_genotype_codes(sample_count, 2));
    codes.push_back(make_genotype_codes(sample_count, 3));
    codes.push_back(make_genotype_codes(sample_count, 0));
    codes.push_back(make_genotype_codes(sample_count, 1));
    codes.push_back(std::vector<int>(sample_count, -1));

    // Missing, heterozygous and both homozygous genotypes on both sides of
    // the 64-bit word boundary, in the second word and in its used tail.
    codes[0][62] = 0;
    codes[0][63] = -1;
    codes[0][64] = 1;
    codes[0][65] = 2;
    codes[0][66] = 0;
    codes[0][69] = 1;
    codes[1][62] = 1;
    codes[1][63] = 2;
    codes[1][64] = 0;
    codes[1][65] = -1;
    codes[1][66] = 2;
    codes[1][69] = 0;

    const std::pair<BitRows, BitRows> planes = make_planes(codes);
    const std::vector<int> chromosomes{1, 1, 23, 23, 24, 24, 1};
    const std::vector<std::string> second_alleles{"A", "A", "A", "A", "A", "A", "A"};
    const std::vector<std::string> reference_alleles{"A", "G", "G", "A", "G", "A", "G"};
    std::vector<int> sex(sample_count);
    for (std::size_t i = 0; i < sample_count; i++) sex[i] = static_cast<int>(i % 3);
    std::vector<int> include;
    for (std::size_t i = 0; i < codes.size(); i++) include.push_back(static_cast<int>(i));

    std::vector<int> keep(sample_count);
    for (std::size_t i = 0; i < sample_count; i++) keep[i] = static_cast<int>(i);
    if (!check_mu_against_reference(keep, include, sex, chromosomes, planes.first, planes.second,
                                    second_alleles, reference_alleles, codes.size(), true,
                                    "mu word layout with identity keep")) return false;

    // A scrambled subset: the order and the holes exercise the kept mask and
    // the per-sample weight positions.
    std::vector<int> scrambled;
    for (std::size_t i = 0; i < sample_count; i += 2) {
        scrambled.push_back(static_cast<int>((i * 37) % sample_count));
    }
    return check_mu_against_reference(scrambled, include, sex, chromosomes, planes.first, planes.second,
                                      second_alleles, reference_alleles, codes.size(), true,
                                      "mu word layout with non-identity keep");
}

struct IbcReference {
    std::vector<double> no_miss;
    std::vector<double> f1;
    std::vector<double> f2;
    std::vector<double> f3;
    std::vector<double> f1_weighted;
    std::vector<double> f2_weighted;
    std::vector<double> f4;
    std::vector<double> f5;
    std::vector<double> f6;
    std::vector<double> f7;
    std::vector<double> rare_hom;
    std::vector<double> common_hom;
};

// The estimators written out as the per-sample scalar sums they are, so the
// word-block and keep-fallback paths of write_ibc have a reference that is
// independent of them.
IbcReference reference_ibc(const population::IbcInput& input, bool all_estimators) {
    const int marker_count = static_cast<int>(input.include_.size());
    const int sample_count = static_cast<int>(input.keep_.size());
    std::vector<double> heterozygosity(marker_count), h_inverse(marker_count), weight(marker_count);
    std::vector<double> allele_freq(marker_count), p_over_q(marker_count), q_over_p(marker_count);
    for (int j = 0; j < marker_count; j++) {
        const int marker = input.include_[j];
        allele_freq[j] = 0.5 * input.mu_[marker];
        heterozygosity[j] = 2.0 * allele_freq[j] * (1.0 - allele_freq[j]);
        p_over_q[j] = allele_freq[j] / (1.0 - allele_freq[j]);
        if (std::fabs(p_over_q[j]) < 1.0e-50) q_over_p[j] = 0.0;
        else q_over_p[j] = 1.0 / p_over_q[j];
        weight[j] = heterozygosity[j] / (1.0 - heterozygosity[j]);
        if (std::fabs(heterozygosity[j]) < 1.0e-50) h_inverse[j] = 0.0;
        else h_inverse[j] = 1.0 / heterozygosity[j];
    }

    IbcReference result;
    result.no_miss.assign(sample_count, 0.0);
    result.f1.assign(sample_count, 0.0);
    result.f2.assign(sample_count, 0.0);
    result.f3.assign(sample_count, 0.0);
    if (all_estimators) {
        result.f1_weighted.assign(sample_count, 0.0);
        result.f2_weighted.assign(sample_count, 0.0);
        result.f4.assign(sample_count, 0.0);
        result.f5.assign(sample_count, 0.0);
        result.f6.assign(sample_count, 0.0);
        result.f7.assign(sample_count, 0.0);
        result.rare_hom.assign(sample_count, 0.0);
        result.common_hom.assign(sample_count, 0.0);
    }
    for (int i = 0; i < sample_count; i++) {
        double sum_weight = 0.0;
        double sum_h = 0.0;
        for (int k = 0; k < marker_count; k++) {
            const int marker = input.include_[k];
            const int sample = input.keep_[i];
            if (!input.snp1_[marker][sample] || input.snp2_[marker][sample]) {
                double value = input.snp1_[marker][sample] + input.snp2_[marker][sample];
                if (input.second_alleles_[marker] == input.reference_alleles_[marker]) value = 2.0 - value;
                double term = (value - input.mu_[marker]) * (value - input.mu_[marker]);
                if (all_estimators) result.f4[i] += term;
                term *= h_inverse[k];
                result.f1[i] += term;
                if (all_estimators) result.f1_weighted[i] += term * weight[k];
                term = heterozygosity[k] - value * (2.0 - value);
                if (all_estimators) result.f6[i] += term;
                term *= h_inverse[k];
                result.f2[i] += term;
                if (all_estimators) result.f2_weighted[i] += term * weight[k];
                term = value * (value - 1.0 - input.mu_[marker]) + input.mu_[marker] * allele_freq[k];
                result.f3[i] += term * h_inverse[k];
                if (all_estimators) {
                    result.f5[i] += term;
                    sum_weight += weight[k];
                    sum_h += heterozygosity[k];
                    if (value < 0.1) result.f7[i] += p_over_q[k];
                    else if (value > 1.9) result.f7[i] += q_over_p[k];
                    if (value < 0.1) {
                        if (allele_freq[k] > 0.5) result.rare_hom[i] += 1.0;
                        else result.common_hom[i] += 1.0;
                    } else if (value > 1.9) {
                        if (allele_freq[k] < 0.5) result.rare_hom[i] += 1.0;
                        else result.common_hom[i] += 1.0;
                    }
                }
                result.no_miss[i] += 1.0;
            }
        }
        result.f1[i] /= result.no_miss[i];
        result.f2[i] /= result.no_miss[i];
        result.f3[i] /= result.no_miss[i];
        if (all_estimators) {
            result.f1_weighted[i] /= sum_weight;
            result.f2_weighted[i] /= sum_weight;
            result.f4[i] /= sum_h;
            result.f5[i] /= sum_h;
            result.f6[i] /= sum_h;
            result.rare_hom[i] /= result.no_miss[i];
            result.common_hom[i] /= result.no_miss[i];
            result.f7[i] /= result.no_miss[i];
        }
    }
    return result;
}

std::string format_ibc(const population::IbcInput& input, bool all_estimators) {
    const IbcReference result = reference_ibc(input, all_estimators);
    const int sample_count = static_cast<int>(input.keep_.size());
    std::ostringstream output;
    if (all_estimators) {
        output << "FID\tIID\tNOMISS\tP_RARE_HOM\tP_COMM_HOM\tFhat1\tFhat1_w\tFhat2\tFhat2_w\tFhat3\tFhat4\tFhat5\tFhat6\tFhat7" << std::endl;
        for (int i = 0; i < sample_count; i++) {
            const int sample = input.keep_[i];
            output << input.family_ids_[sample] << "\t" << input.individual_ids_[sample] << "\t" << result.no_miss[i]
                   << "\t" << result.rare_hom[i] << "\t" << result.common_hom[i] << "\t" << result.f1[i] - 1.0
                   << "\t" << result.f1_weighted[i] - 1.0 << "\t" << result.f2[i] << "\t" << result.f2_weighted[i]
                   << "\t" << result.f3[i] << "\t" << result.f4[i] - 1.0 << "\t" << result.f5[i] << "\t" << result.f6[i]
                   << "\t" << result.f7[i] << std::endl;
        }
    } else {
        output << "FID\tIID\tNOMISS\tFhat1\tFhat2\tFhat3" << std::endl;
        for (int i = 0; i < sample_count; i++) {
            const int sample = input.keep_[i];
            output << input.family_ids_[sample] << "\t" << input.individual_ids_[sample] << "\t" << result.no_miss[i]
                   << "\t" << result.f1[i] - 1.0 << "\t" << result.f2[i] << "\t" << result.f3[i] << std::endl;
        }
    }
    return output.str();
}

std::filesystem::path ibc_output_prefix(const std::string& name) {
    static int case_index = 0;
    return std::filesystem::temp_directory_path() /
           ("gcta_population_ibc_" + std::to_string(case_index++) + "_" + name);
}

std::string read_file_text(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    std::ostringstream contents;
    contents << input.rdbuf();
    return contents.str();
}

bool check_ibc_output(const population::IbcInput& input, bool all_estimators,
                      const std::string& name, const char* message) {
    const std::filesystem::path prefix = ibc_output_prefix(name);
    population::write_ibc(all_estimators, input, prefix.string());
    const std::string actual = read_file_text(prefix.string() + ".ibc");
    std::error_code error;
    std::filesystem::remove(prefix.string() + ".ibc", error);

    const std::string expected = format_ibc(input, all_estimators);
    if (actual == expected) return true;
    std::istringstream actual_stream(actual);
    std::istringstream expected_stream(expected);
    std::string actual_line;
    std::string expected_line;
    int line = 0;
    while (std::getline(actual_stream, actual_line) && std::getline(expected_stream, expected_line)) {
        line++;
        if (actual_line != expected_line) {
            std::cerr << message << " at line " << line << ":\n"
                      << "  actual:   " << actual_line << "\n"
                      << "  expected: " << expected_line << std::endl;
            return false;
        }
    }
    std::cerr << message << " after line " << line << std::endl;
    return false;
}

bool test_ibc_estimators() {
    const std::size_t sample_count = 150;
    std::vector<std::vector<int>> codes;
    for (int shift = 0; shift < 6; shift++) codes.push_back(make_genotype_codes(sample_count, shift));
    codes.push_back(std::vector<int>(sample_count, -1));

    // Missing, heterozygous and both homozygous calls next to the boundaries
    // of the first, second and last words. Sample 147 is missing everywhere
    // and leaves no observed call for the final division.
    codes[0][62] = -1;
    codes[0][63] = 0;
    codes[0][64] = 1;
    codes[0][65] = 2;
    codes[1][62] = 2;
    codes[1][63] = 1;
    codes[1][64] = 0;
    codes[1][65] = -1;
    codes[2][126] = -1;
    codes[2][127] = 2;
    codes[2][128] = 0;
    codes[2][129] = 1;
    codes[3][126] = 2;
    codes[3][127] = -1;
    codes[3][128] = 1;
    codes[3][129] = 0;
    codes[4][148] = -1;
    codes[4][149] = 2;
    codes[5][148] = 2;
    codes[5][149] = -1;
    for (std::vector<int>& marker_codes : codes) marker_codes[147] = -1;

    const std::pair<BitRows, BitRows> planes = make_planes(codes);
    const std::vector<std::string> second_alleles(7, "A");
    const std::vector<std::string> reference_alleles{"A", "G", "A", "G", "A", "G", "A"};
    const std::vector<int> include{2, 0, 5, 1, 4, 3, 6};
    const std::vector<double> mu{0.25, 1.25, 1.0, 0.5, 1.75, 0.0, 2.0};
    std::vector<std::string> family_ids(sample_count);
    std::vector<std::string> individual_ids(sample_count);
    for (std::size_t i = 0; i < sample_count; i++) {
        family_ids[i] = "F" + std::to_string(i);
        individual_ids[i] = "I" + std::to_string(i);
    }
    std::vector<int> identity_keep(sample_count);
    for (std::size_t i = 0; i < sample_count; i++) identity_keep[i] = static_cast<int>(i);
    std::vector<int> scrambled_keep;
    for (std::size_t i = 0; i < 100; i++) {
        scrambled_keep.push_back(static_cast<int>((37 * i) % sample_count));
    }

    const population::IbcInput identity_input{include, identity_keep, planes.first, planes.second,
                                              second_alleles, reference_alleles, mu, family_ids,
                                              individual_ids};
    bool passed = true;
    if (!check_ibc_output(identity_input, false, "identity", "ibc identity estimators differ")) passed = false;
    if (!check_ibc_output(identity_input, true, "identity_all", "ibc identity all estimators differ")) passed = false;

    const population::IbcInput scrambled_input{include, scrambled_keep, planes.first, planes.second,
                                               second_alleles, reference_alleles, mu, family_ids,
                                               individual_ids};
    if (!check_ibc_output(scrambled_input, false, "scrambled", "ibc non-identity estimators differ")) passed = false;
    if (!check_ibc_output(scrambled_input, true, "scrambled_all", "ibc non-identity all estimators differ")) passed = false;
    return passed;
}

bool test_chromosome_x_scaling() {
    population::Matrix<float> genotypes = make_matrix<float>({{2.0, 100000.0},
                                                              {6.0, 8.0},
                                                              {10.0, 12.0}});
    population::scale_chromosome_x(genotypes, {1, 2, 0}, {0, 1, 2}, true);

    const population::Matrix<float> expected_x = make_matrix<float>({{1.41421356, 0.0},
                                                                     {6.0, 8.0},
                                                                     {10.0, 12.0}});
    return check_matrix(genotypes, expected_x, 1e-6, "chromosome X scaling with missing");
}

bool test_chromosome_x_keep_mapping() {
    population::Matrix<float> genotypes = make_matrix<float>({{1.0, 100000.0},
                                                              {2.0, 3.0},
                                                              {4.0, 5.0}});
    population::scale_chromosome_x(genotypes, {1, 2, 1}, {2, 0, 1}, false);

    const population::Matrix<float> expected_x = make_matrix<float>({{0.70710678, 100000.0},
                                                                     {1.41421356, 2.12132034},
                                                                     {4.0, 5.0}});
    return check_matrix(genotypes, expected_x, 1e-6, "chromosome X keep mapping");
}

bool check_mapping(const population::SubpopulationMapping& mapping,
                   const std::vector<std::string>& labels,
                   const std::vector<std::string>& names,
                   const char* message) {
    return check(mapping.labels_ == labels, message) &&
           check(mapping.names_ == names, message);
}

bool test_noncontiguous_keep_with_unknown_ids() {
    const std::vector<std::string> family_ids{"F1", "F2", "F3", "F4"};
    const std::vector<std::string> individual_ids{"I1", "I2", "I3", "I4"};
    const std::vector<int> keep{2, 0};
    const std::vector<std::string> ids{"F9:I9", "F3:I3", "F1:I1"};
    const std::vector<std::vector<std::string>> label_rows{{"ignored"}, {"gamma"}, {"alpha"}};
    return check_mapping(population::map_subpopulations(family_ids, individual_ids, keep, ids, label_rows),
                         {"gamma", "alpha"}, {"alpha", "gamma"},
                         "noncontiguous keep with unknown IDs mapped incorrectly");
}

bool test_duplicate_composite_samples() {
    const std::vector<std::string> family_ids{"F1", "F1", "F1"};
    const std::vector<std::string> individual_ids{"I1", "I1", "I2"};
    const std::vector<int> keep{0, 1, 2};
    const std::vector<std::string> ids{"F1:I1", "F1:I1"};
    const std::vector<std::vector<std::string>> label_rows{{"early"}, {"late"}};
    return check_mapping(population::map_subpopulations(family_ids, individual_ids, keep, ids, label_rows),
                         {"late", "", ""}, {"", "late"},
                         "duplicate composite samples did not use the first map position");
}

bool test_duplicate_input_labels() {
    const std::vector<std::string> family_ids{"F1", "F2"};
    const std::vector<std::string> individual_ids{"I1", "I2"};
    const std::vector<int> keep{0, 1};
    const std::vector<std::string> ids{"F1:I1", "F2:I2", "F1:I1"};
    const std::vector<std::vector<std::string>> label_rows{{"B"}, {"A"}, {"C"}};
    return check_mapping(population::map_subpopulations(family_ids, individual_ids, keep, ids, label_rows),
                         {"C", "A"}, {"A", "C"},
                         "duplicate input labels did not keep the last write");
}

bool test_empty_labels_are_preserved() {
    const std::vector<std::string> family_ids{"F1", "F2"};
    const std::vector<std::string> individual_ids{"I1", "I2"};
    const std::vector<int> keep{0, 1};
    const std::vector<std::string> ids{"F1:I1", "F2:I2"};
    const std::vector<std::vector<std::string>> label_rows{{""}, {"B"}};
    return check_mapping(population::map_subpopulations(family_ids, individual_ids, keep, ids, label_rows),
                         {"", "B"}, {"", "B"},
                         "empty labels were not preserved");
}

bool test_names_are_sorted_and_unique() {
    const std::vector<std::string> family_ids{"F1", "F2", "F3"};
    const std::vector<std::string> individual_ids{"I1", "I2", "I3"};
    const std::vector<int> keep{0, 1, 2};
    const std::vector<std::string> ids{"F1:I1", "F2:I2", "F3:I3"};
    const std::vector<std::vector<std::string>> label_rows{{"beta"}, {"alpha"}, {"beta"}};
    return check_mapping(population::map_subpopulations(family_ids, individual_ids, keep, ids, label_rows),
                         {"beta", "alpha", "beta"}, {"alpha", "beta"},
                         "population names were not sorted and unique");
}

bool test_empty_input() {
    const std::vector<std::string> family_ids{"F1", "F2"};
    const std::vector<std::string> individual_ids{"I1", "I2"};
    const std::vector<int> keep{0, 1};
    const std::vector<std::string> ids;
    const std::vector<std::vector<std::string>> label_rows;
    if (!check_mapping(population::map_subpopulations(family_ids, individual_ids, keep, ids, label_rows),
                       {"", ""}, {""}, "empty input IDs did not leave resized empty labels")) return false;
    const std::vector<int> empty_keep;
    return check_mapping(population::map_subpopulations({}, {}, empty_keep, ids, label_rows),
                         {}, {}, "empty samples produced labels or names");
}

} // namespace

int main() {
    if (!test_float_nondosage_standardization()) return 1;
    if (!test_float_nondosage_design_entries()) return 1;
    if (!test_float_dosage_missing_to_zero()) return 1;
    if (!test_float_dosage_keep_missing()) return 1;
    if (!test_double_nondosage_keep_missing()) return 1;
    if (!test_double_nondosage_zero_variance()) return 1;
    if (!test_double_dosage_zero_variance()) return 1;
    if (!test_double_dosage_standardization()) return 1;
    if (!test_double_dosage_missing_to_zero()) return 1;
    if (!test_mu_noncontiguous_include_and_keep()) return 1;
    if (!test_mu_hardcall_missing_flip_and_empty_weight()) return 1;
    if (!test_mu_chromosome_x_sex_weights()) return 1;
    if (!test_mu_chromosome_x_without_missing_sex()) return 1;
    if (!test_mu_chromosome_x_all_male()) return 1;
    if (!test_mu_other_chromosome_weight()) return 1;
    if (!test_mu_dosage_missing_values()) return 1;
    if (!test_mu_word_layout()) return 1;
    if (!test_ibc_estimators()) return 1;
    if (!test_chromosome_x_scaling()) return 1;
    if (!test_chromosome_x_keep_mapping()) return 1;
    if (!test_noncontiguous_keep_with_unknown_ids()) return 1;
    if (!test_duplicate_composite_samples()) return 1;
    if (!test_duplicate_input_labels()) return 1;
    if (!test_empty_labels_are_preserved()) return 1;
    if (!test_names_are_sorted_and_unique()) return 1;
    if (!test_empty_input()) return 1;
    return 0;
}
