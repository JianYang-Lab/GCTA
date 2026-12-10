#include "analysis/mlma/MLMAGenotype.h"

#include "data/individual/BitRow.hpp"

#include <cmath>
#include <cstddef>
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

class Capture {
  public:
    Capture() : previous_(std::cout.rdbuf(output_.rdbuf())) {
    }
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(previous_);
    }
    std::string str() {
        std::cout.flush();
        return output_.str();
    }

  private:
    std::ostringstream output_;
    std::streambuf* previous_;
};

template <typename Callback>
std::string capture_stdout(Callback callback) {
    Capture capture;
    callback();
    return capture.str();
}

bool equals(const std::vector<float>& actual, const std::vector<float>& expected,
            const char* message) {
    if (actual.size() != expected.size()) {
        std::cerr << message << ": size " << actual.size() << " != " << expected.size() << std::endl;
        return false;
    }
    for (std::size_t i = 0; i < actual.size(); i++) {
        if (actual[i] == expected[i]) continue;
        std::cerr << message << ": element " << i << " " << actual[i] << " != " << expected[i] << std::endl;
        return false;
    }
    return true;
}

// Mirrors the legacy float buffer: center with a promoted double, store as float, then scale.
float standard_value(float value, double mean, double scale) {
    float result = value;
    result -= mean;
    result *= scale;
    return result;
}

bool test_hard_recode() {
    const std::vector<int> keep{3, 0, 2};
    const std::vector<int> include{2, 0, 1};
    const std::vector<std::string> allele1{"A", "C", "G"};
    const std::vector<std::string> ref_a{"A", "T", "G"};

    // Marker 0 keeps the reference allele, marker 1 is flipped and marker 2 is monomorphic.
    const BitRows snp1 = make_bits({
        {true, true, false, false},
        {false, false, true, true},
        {false, false, false, false},
    });
    const BitRows snp2 = make_bits({
        {true, false, true, false},
        {false, true, false, true},
        {false, false, false, false},
    });

    std::vector<float> genotypes(9, -123.0f);
    std::vector<std::vector<float>> geno_dose;
    const std::string log = capture_stdout([&]() {
        mlma_genotype::recode(genotypes.data(), keep, include, false, geno_dose, snp1, snp2, allele1, ref_a);
    });

    if (!check(log == "Recoding genotypes (individual major mode) ...\n",
               "MLMA genotype recode log differs")) return false;

    // Rows are samples 3, 0 and 2; columns are markers 2, 0 and 1.
    const std::vector<float> expected{
        0.0f,
        0.0f,
        0.0f,
        0.0f,
        2.0f,
        2.0f,
        0.0f,
        1.0f,
        1e6f,
    };
    return equals(genotypes, expected, "MLMA genotype hard recode buffer differs");
}

bool test_hard_standardize() {
    const std::vector<int> keep{3, 0, 2};
    const std::vector<int> include{2, 0, 1};
    const std::vector<double> mu{0.2, 0.4, 0.0};
    const std::vector<float> recoded{
        0.0f,
        0.0f,
        0.0f,
        0.0f,
        2.0f,
        2.0f,
        0.0f,
        1.0f,
        1e6f,
    };

    // Hard-call scales come from mu*(1 - 0.5*mu) for each included marker; marker 2 is first and
    // has a zero scale.
    const double scale_marker0 = std::sqrt(1.0 / (0.2 * (1.0 - 0.5 * 0.2)));
    const double scale_marker1 = std::sqrt(1.0 / (0.4 * (1.0 - 0.5 * 0.4)));
    const double zero_scale = 0.0;

    std::vector<float> genotypes = recoded;
    std::vector<double> sd;
    mlma_genotype::standardize(genotypes.data(), sd, false, keep, include, mu, false);
    if (!check(sd.size() == 3, "MLMA genotype hard scale count differs")) return false;
    if (!check(sd[0] == zero_scale, "MLMA genotype hard zero scale differs")) return false;
    if (!check(sd[1] == scale_marker0, "MLMA genotype hard scale 0 differs")) return false;
    if (!check(sd[2] == scale_marker1, "MLMA genotype hard scale 1 differs")) return false;

    const std::vector<float> expected_missing_kept{
        standard_value(0.0f, 0.0, zero_scale),
        standard_value(0.0f, 0.2, scale_marker0),
        standard_value(0.0f, 0.4, scale_marker1),
        standard_value(0.0f, 0.0, zero_scale),
        standard_value(2.0f, 0.2, scale_marker0),
        standard_value(2.0f, 0.4, scale_marker1),
        standard_value(0.0f, 0.0, zero_scale),
        standard_value(1.0f, 0.2, scale_marker0),
        1e6f,
    };
    if (!equals(genotypes, expected_missing_kept, "MLMA genotype hard standardized buffer differs")) return false;

    genotypes = recoded;
    mlma_genotype::standardize(genotypes.data(), sd, true, keep, include, mu, false);
    const std::vector<float> expected_missing_zero{
        standard_value(0.0f, 0.0, zero_scale),
        standard_value(0.0f, 0.2, scale_marker0),
        standard_value(0.0f, 0.4, scale_marker1),
        standard_value(0.0f, 0.0, zero_scale),
        standard_value(2.0f, 0.2, scale_marker0),
        standard_value(2.0f, 0.4, scale_marker1),
        standard_value(0.0f, 0.0, zero_scale),
        standard_value(1.0f, 0.2, scale_marker0),
        0.0f,
    };
    return equals(genotypes, expected_missing_zero, "MLMA genotype hard missing-with-mu buffer differs");
}

bool test_dosage_recode() {
    const std::vector<int> keep{2, 3};
    const std::vector<int> include{1, 0};
    const std::vector<std::string> allele1{"A", "C"};
    const std::vector<std::string> ref_a{"A", "G"};
    std::vector<std::vector<float>> geno_dose{
        {0.1f, 0.2f},
        {0.3f, 0.4f},
        {0.25f, 1e6f},
        {1.5f, 2.75f},
    };
    const BitRows snp1;
    const BitRows snp2;

    std::vector<float> genotypes(4, -123.0f);
    const std::string log = capture_stdout([&]() {
        mlma_genotype::recode(genotypes.data(), keep, include, true, geno_dose, snp1, snp2, allele1, ref_a);
    });

    if (!check(log == "Recoding genotypes (individual major mode) ...\n",
               "MLMA dosage recode log differs")) return false;

    // Marker 1 is flipped, marker 0 keeps the reference; the missing dosage stays a 1e6 sentinel.
    const std::vector<float> expected{1e6f, 0.25f, -0.75f, 1.5f};
    if (!equals(genotypes, expected, "MLMA genotype dosage recode buffer differs")) return false;

    if (!check(geno_dose[0].empty() && geno_dose[1].empty(),
               "MLMA genotype dosage clear did not target output rows 0 and 1")) return false;
    const std::vector<float> kept_row2{0.25f, 1e6f};
    const std::vector<float> kept_row3{1.5f, 2.75f};
    if (!equals(geno_dose[2], kept_row2, "MLMA genotype dosage cleared input row 2")) return false;
    return equals(geno_dose[3], kept_row3, "MLMA genotype dosage cleared input row 3");
}

bool test_dosage_standardize() {
    const std::vector<int> keep{2, 3};
    const std::vector<int> include{1, 0};
    const std::vector<double> mu{0.25, 0.5};
    const std::vector<float> recoded{1e6f, 0.25f, -0.75f, 1.5f};

    // Dosage scale 0 includes the (1e6 - 0.5)^2 sentinel; scale 1 has variance 1.5625.
    const double variance0 = (1e6 - 0.5) * (1e6 - 0.5) + (-0.75 - 0.5) * (-0.75 - 0.5);
    const double variance1 = (0.25 - 0.25) * (0.25 - 0.25) + (1.5 - 0.25) * (1.5 - 0.25);

    std::vector<float> genotypes = recoded;
    std::vector<double> sd;
    mlma_genotype::standardize(genotypes.data(), sd, false, keep, include, mu, true);
    if (!check(sd.size() == 2, "MLMA genotype dosage scale count differs")) return false;
    if (!check(sd[0] == std::sqrt(1.0 / variance0), "MLMA genotype dosage scale 0 differs")) return false;
    if (!check(sd[0] == std::sqrt(1.0 / 999999000001.8125),
               "MLMA genotype dosage scale 0 does not include the 1e6 sentinel")) return false;
    if (!check(sd[1] == std::sqrt(1.0 / variance1), "MLMA genotype dosage scale 1 differs")) return false;
    if (!check(sd[1] == 0.8, "MLMA genotype dosage scale 1 value differs")) return false;

    const std::vector<float> expected_missing_kept{
        1e6f,
        standard_value(0.25f, 0.25, sd[1]),
        standard_value(-0.75f, 0.5, sd[0]),
        standard_value(1.5f, 0.25, sd[1]),
    };
    if (!equals(genotypes, expected_missing_kept, "MLMA genotype dosage standardized buffer differs")) return false;

    genotypes = recoded;
    mlma_genotype::standardize(genotypes.data(), sd, true, keep, include, mu, true);
    const std::vector<float> expected_missing_zero{
        0.0f,
        standard_value(0.25f, 0.25, sd[1]),
        standard_value(-0.75f, 0.5, sd[0]),
        standard_value(1.5f, 0.25, sd[1]),
    };
    return equals(genotypes, expected_missing_zero, "MLMA genotype dosage missing-with-mu buffer differs");
}

} // namespace

int main() {
    return test_hard_recode() && test_hard_standardize() && test_dosage_recode() && test_dosage_standardize() ? 0 : 1;
}
