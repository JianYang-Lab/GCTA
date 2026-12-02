#include "analysis/mlma/MLMAGenotype.h"

#include <cmath>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

class Capture {
  public:
    Capture() : previous(std::cout.rdbuf(output.rdbuf())) {
    }
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(previous);
    }
    std::string str() {
        std::cout.flush();
        return output.str();
    }

  private:
    std::ostringstream output;
    std::streambuf* previous;
};

template <typename Callback>
std::string captureStdout(Callback callback) {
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
float standardValue(float value, double mean, double scale) {
    float result = value;
    result -= mean;
    result *= scale;
    return result;
}

bool testHardRecode() {
    const std::vector<int> keep{3, 0, 2};
    const std::vector<int> include{2, 0, 1};
    const std::vector<std::string> allele1{"A", "C", "G"};
    const std::vector<std::string> refA{"A", "T", "G"};

    // Marker 0 keeps the reference allele, marker 1 is flipped and marker 2 is monomorphic.
    std::vector<std::vector<bool>> snp1(3, std::vector<bool>(4, false));
    std::vector<std::vector<bool>> snp2(3, std::vector<bool>(4, false));
    snp1[0] = {true, true, false, false};
    snp2[0] = {true, false, true, false};
    snp1[1] = {false, false, true, true};
    snp2[1] = {false, true, false, true};

    std::vector<float> genotypes(9, -123.0f);
    std::vector<std::vector<float>> genoDose;
    const std::string log = captureStdout([&]() {
        MLMAGenotype::recode(genotypes.data(), keep, include, false, genoDose, snp1, snp2, allele1, refA);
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

bool testHardStandardize() {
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
    const double scaleMarker0 = std::sqrt(1.0 / (0.2 * (1.0 - 0.5 * 0.2)));
    const double scaleMarker1 = std::sqrt(1.0 / (0.4 * (1.0 - 0.5 * 0.4)));
    const double zeroScale = 0.0;

    std::vector<float> genotypes = recoded;
    std::vector<double> sd;
    MLMAGenotype::standardize(genotypes.data(), sd, false, keep, include, mu, false);
    if (!check(sd.size() == 3, "MLMA genotype hard scale count differs")) return false;
    if (!check(sd[0] == zeroScale, "MLMA genotype hard zero scale differs")) return false;
    if (!check(sd[1] == scaleMarker0, "MLMA genotype hard scale 0 differs")) return false;
    if (!check(sd[2] == scaleMarker1, "MLMA genotype hard scale 1 differs")) return false;

    const std::vector<float> expectedMissingKept{
        standardValue(0.0f, 0.0, zeroScale),
        standardValue(0.0f, 0.2, scaleMarker0),
        standardValue(0.0f, 0.4, scaleMarker1),
        standardValue(0.0f, 0.0, zeroScale),
        standardValue(2.0f, 0.2, scaleMarker0),
        standardValue(2.0f, 0.4, scaleMarker1),
        standardValue(0.0f, 0.0, zeroScale),
        standardValue(1.0f, 0.2, scaleMarker0),
        1e6f,
    };
    if (!equals(genotypes, expectedMissingKept, "MLMA genotype hard standardized buffer differs")) return false;

    genotypes = recoded;
    MLMAGenotype::standardize(genotypes.data(), sd, true, keep, include, mu, false);
    const std::vector<float> expectedMissingZero{
        standardValue(0.0f, 0.0, zeroScale),
        standardValue(0.0f, 0.2, scaleMarker0),
        standardValue(0.0f, 0.4, scaleMarker1),
        standardValue(0.0f, 0.0, zeroScale),
        standardValue(2.0f, 0.2, scaleMarker0),
        standardValue(2.0f, 0.4, scaleMarker1),
        standardValue(0.0f, 0.0, zeroScale),
        standardValue(1.0f, 0.2, scaleMarker0),
        0.0f,
    };
    return equals(genotypes, expectedMissingZero, "MLMA genotype hard missing-with-mu buffer differs");
}

bool testDosageRecode() {
    const std::vector<int> keep{2, 3};
    const std::vector<int> include{1, 0};
    const std::vector<std::string> allele1{"A", "C"};
    const std::vector<std::string> refA{"A", "G"};
    std::vector<std::vector<float>> genoDose{
        {0.1f, 0.2f},
        {0.3f, 0.4f},
        {0.25f, 1e6f},
        {1.5f, 2.75f},
    };
    const std::vector<std::vector<bool>> snp1;
    const std::vector<std::vector<bool>> snp2;

    std::vector<float> genotypes(4, -123.0f);
    const std::string log = captureStdout([&]() {
        MLMAGenotype::recode(genotypes.data(), keep, include, true, genoDose, snp1, snp2, allele1, refA);
    });

    if (!check(log == "Recoding genotypes (individual major mode) ...\n",
               "MLMA dosage recode log differs")) return false;

    // Marker 1 is flipped, marker 0 keeps the reference; the missing dosage stays a 1e6 sentinel.
    const std::vector<float> expected{1e6f, 0.25f, -0.75f, 1.5f};
    if (!equals(genotypes, expected, "MLMA genotype dosage recode buffer differs")) return false;

    if (!check(genoDose[0].empty() && genoDose[1].empty(),
               "MLMA genotype dosage clear did not target output rows 0 and 1")) return false;
    const std::vector<float> keptRow2{0.25f, 1e6f};
    const std::vector<float> keptRow3{1.5f, 2.75f};
    if (!equals(genoDose[2], keptRow2, "MLMA genotype dosage cleared input row 2")) return false;
    return equals(genoDose[3], keptRow3, "MLMA genotype dosage cleared input row 3");
}

bool testDosageStandardize() {
    const std::vector<int> keep{2, 3};
    const std::vector<int> include{1, 0};
    const std::vector<double> mu{0.25, 0.5};
    const std::vector<float> recoded{1e6f, 0.25f, -0.75f, 1.5f};

    // Dosage scale 0 includes the (1e6 - 0.5)^2 sentinel; scale 1 has variance 1.5625.
    const double variance0 = (1e6 - 0.5) * (1e6 - 0.5) + (-0.75 - 0.5) * (-0.75 - 0.5);
    const double variance1 = (0.25 - 0.25) * (0.25 - 0.25) + (1.5 - 0.25) * (1.5 - 0.25);

    std::vector<float> genotypes = recoded;
    std::vector<double> sd;
    MLMAGenotype::standardize(genotypes.data(), sd, false, keep, include, mu, true);
    if (!check(sd.size() == 2, "MLMA genotype dosage scale count differs")) return false;
    if (!check(sd[0] == std::sqrt(1.0 / variance0), "MLMA genotype dosage scale 0 differs")) return false;
    if (!check(sd[0] == std::sqrt(1.0 / 999999000001.8125),
               "MLMA genotype dosage scale 0 does not include the 1e6 sentinel")) return false;
    if (!check(sd[1] == std::sqrt(1.0 / variance1), "MLMA genotype dosage scale 1 differs")) return false;
    if (!check(sd[1] == 0.8, "MLMA genotype dosage scale 1 value differs")) return false;

    const std::vector<float> expectedMissingKept{
        1e6f,
        standardValue(0.25f, 0.25, sd[1]),
        standardValue(-0.75f, 0.5, sd[0]),
        standardValue(1.5f, 0.25, sd[1]),
    };
    if (!equals(genotypes, expectedMissingKept, "MLMA genotype dosage standardized buffer differs")) return false;

    genotypes = recoded;
    MLMAGenotype::standardize(genotypes.data(), sd, true, keep, include, mu, true);
    const std::vector<float> expectedMissingZero{
        0.0f,
        standardValue(0.25f, 0.25, sd[1]),
        standardValue(-0.75f, 0.5, sd[0]),
        standardValue(1.5f, 0.25, sd[1]),
    };
    return equals(genotypes, expectedMissingZero, "MLMA genotype dosage missing-with-mu buffer differs");
}

} // namespace

int main() {
    return testHardRecode() && testHardStandardize() && testDosageRecode() && testDosageStandardize() ? 0 : 1;
}
