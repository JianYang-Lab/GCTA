#include "analysis/mlma/MLMAGrm.h"

#include <Eigen/Core>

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

// Read the lower triangle of the row-major n by n buffer in (row, column) order.
std::vector<float> lowerTriangle(const float* matrix, unsigned long numIndi) {
    std::vector<float> values;
    for (unsigned long i = 0; i < numIndi; i++) {
        for (unsigned long j = 0; j <= i; j++) values.push_back(matrix[i * numIndi + j]);
    }
    return values;
}

std::vector<float> lowerTriangle(const Eigen::MatrixXf& matrix, unsigned long numIndi) {
    std::vector<float> values;
    for (unsigned long i = 0; i < numIndi; i++) {
        for (unsigned long j = 0; j <= i; j++) values.push_back(matrix(i, j));
    }
    return values;
}

bool testAssemble(bool inbred) {
    const unsigned long numIndi = 3, numMarker = 2;
    // Rows are samples 0 to 2; the third row carries the missing sentinel 1e6.
    std::vector<float> geno{
        0.5f,
        -1.0f,
        1.5f,
        2.0f,
        1e6f,
        1e6f,
    };
    std::vector<double> sd{2.0, 4.0};
    std::vector<float> grm(numIndi * numIndi, -999.0f);
    Eigen::MatrixXf grmN = Eigen::MatrixXf::Constant(numIndi, numIndi, -1.0f);

    const std::string log = captureStdout([&]() {
        MLMAGrm::assemble(geno.data(), grm.data(), grmN, sd, inbred, numIndi, numMarker);
    });
    if (!check(log == "\nCalculating the genetic relationship matrix (GRM) ... \n",
               "MLMA GRM log differs")) return false;

    // Pairwise nonmissing counts fill the lower triangle only.
    const std::vector<float> expectedCounts{2.0f, 2.0f, 2.0f, 0.0f, 0.0f, 0.0f};
    if (!equals(lowerTriangle(grmN, numIndi), expectedCounts, "MLMA GRM counts differ")) return false;

    // The raw GEMM cross-products are 1.25, -1.25 and 6.25; lower values are divided by the
    // counts and the inbred mode halves that lower triangle.
    const std::vector<float> expectedLower = inbred
                                                 ? std::vector<float>{0.3125f, -0.3125f, 1.5625f, 0.0f, 0.0f, 0.0f}
                                                 : std::vector<float>{0.625f, -0.625f, 3.125f, 0.0f, 0.0f, 0.0f};
    if (!equals(lowerTriangle(grm.data(), numIndi), expectedLower, "MLMA GRM lower triangle differs")) {
        return false;
    }
    // The upper triangle keeps the raw unnormalized cross-product, even with inbreeding.
    if (!check(grm[0 * numIndi + 1] == -1.25f, "MLMA GRM raw upper triangle differs")) return false;
    if (!check(grm[0 * numIndi + 2] == 0.0f && grm[1 * numIndi + 2] == 0.0f,
               "MLMA GRM raw upper missing cross-products differ")) return false;

    const std::vector<double> expectedSd{0.5, 0.25};
    if (sd.size() != expectedSd.size() || sd[0] != expectedSd[0] || sd[1] != expectedSd[1]) {
        std::cerr << "MLMA GRM reciprocal scales differ" << std::endl;
        return false;
    }

    // Valid genotypes become centered unstandardized values and the missing row is zero.
    const std::vector<float> expectedGeno{
        0.25f,
        -0.25f,
        0.75f,
        0.5f,
        0.0f,
        0.0f,
    };
    return equals(geno, expectedGeno, "MLMA GRM centered genotypes differ");
}

bool testZeroScale() {
    const unsigned long numIndi = 2, numMarker = 2;
    // The first marker has a zero standardized scale, so its valid values are rescaled to zero.
    std::vector<float> geno{
        0.0f,
        0.5f,
        0.0f,
        1.5f,
    };
    std::vector<double> sd{0.0, 2.0};
    std::vector<float> grm(numIndi * numIndi, -999.0f);
    Eigen::MatrixXf grmN = Eigen::MatrixXf::Constant(numIndi, numIndi, -1.0f);

    const std::string log = captureStdout([&]() {
        MLMAGrm::assemble(geno.data(), grm.data(), grmN, sd, false, numIndi, numMarker);
    });
    if (!check(log == "\nCalculating the genetic relationship matrix (GRM) ... \n",
               "MLMA GRM zero-scale log differs")) return false;

    const std::vector<float> expectedCounts{2.0f, 2.0f, 2.0f};
    if (!equals(lowerTriangle(grmN, numIndi), expectedCounts, "MLMA GRM zero-scale counts differ")) {
        return false;
    }
    const std::vector<float> expectedLower{0.125f, 0.375f, 1.125f};
    if (!equals(lowerTriangle(grm.data(), numIndi), expectedLower,
                "MLMA GRM zero-scale lower triangle differs")) return false;

    if (!check(sd[0] == 0.0 && sd[1] == 0.5, "MLMA GRM zero-scale reciprocal differs")) {
        return false;
    }
    const std::vector<float> expectedGeno{
        0.0f,
        0.25f,
        0.0f,
        0.75f,
    };
    return equals(geno, expectedGeno, "MLMA GRM zero-scale centered genotypes differ");
}

} // namespace

int main() {
    return testAssemble(false) && testAssemble(true) && testZeroScale() ? 0 : 1;
}
