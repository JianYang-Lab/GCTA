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

// Read the lower triangle of the row-major n by n buffer in (row, column) order.
std::vector<float> lower_triangle(const float* matrix, unsigned long num_indi) {
    std::vector<float> values;
    for (unsigned long i = 0; i < num_indi; i++) {
        for (unsigned long j = 0; j <= i; j++) values.push_back(matrix[i * num_indi + j]);
    }
    return values;
}

std::vector<float> lower_triangle(const Eigen::MatrixXf& matrix, unsigned long num_indi) {
    std::vector<float> values;
    for (unsigned long i = 0; i < num_indi; i++) {
        for (unsigned long j = 0; j <= i; j++) values.push_back(matrix(i, j));
    }
    return values;
}

bool test_assemble(bool inbred) {
    const unsigned long num_indi = 3, num_marker = 2;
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
    std::vector<float> grm(num_indi * num_indi, -999.0f);
    Eigen::MatrixXf grm_n = Eigen::MatrixXf::Constant(num_indi, num_indi, -1.0f);

    const std::string log = capture_stdout([&]() {
        mlma_grm::assemble(geno.data(), grm.data(), grm_n, sd, inbred, num_indi, num_marker);
    });
    if (!check(log == "\nCalculating the genetic relationship matrix (GRM) ... \n",
               "MLMA GRM log differs")) return false;

    // Pairwise nonmissing counts fill the lower triangle only.
    const std::vector<float> expected_counts{2.0f, 2.0f, 2.0f, 0.0f, 0.0f, 0.0f};
    if (!equals(lower_triangle(grm_n, num_indi), expected_counts, "MLMA GRM counts differ")) return false;

    // The raw GEMM cross-products are 1.25, -1.25 and 6.25; lower values are divided by the
    // counts and the inbred mode halves that lower triangle.
    const std::vector<float> expected_lower = inbred
                                                  ? std::vector<float>{0.3125f, -0.3125f, 1.5625f, 0.0f, 0.0f, 0.0f}
                                                  : std::vector<float>{0.625f, -0.625f, 3.125f, 0.0f, 0.0f, 0.0f};
    if (!equals(lower_triangle(grm.data(), num_indi), expected_lower, "MLMA GRM lower triangle differs")) {
        return false;
    }
    // The upper triangle keeps the raw unnormalized cross-product, even with inbreeding.
    if (!check(grm[0 * num_indi + 1] == -1.25f, "MLMA GRM raw upper triangle differs")) return false;
    if (!check(grm[0 * num_indi + 2] == 0.0f && grm[1 * num_indi + 2] == 0.0f,
               "MLMA GRM raw upper missing cross-products differ")) return false;

    const std::vector<double> expected_sd{0.5, 0.25};
    if (sd.size() != expected_sd.size() || sd[0] != expected_sd[0] || sd[1] != expected_sd[1]) {
        std::cerr << "MLMA GRM reciprocal scales differ" << std::endl;
        return false;
    }

    // Valid genotypes become centered unstandardized values and the missing row is zero.
    const std::vector<float> expected_geno{
        0.25f,
        -0.25f,
        0.75f,
        0.5f,
        0.0f,
        0.0f,
    };
    return equals(geno, expected_geno, "MLMA GRM centered genotypes differ");
}

bool test_zero_scale() {
    const unsigned long num_indi = 2, num_marker = 2;
    // The first marker has a zero standardized scale, so its valid values are rescaled to zero.
    std::vector<float> geno{
        0.0f,
        0.5f,
        0.0f,
        1.5f,
    };
    std::vector<double> sd{0.0, 2.0};
    std::vector<float> grm(num_indi * num_indi, -999.0f);
    Eigen::MatrixXf grm_n = Eigen::MatrixXf::Constant(num_indi, num_indi, -1.0f);

    const std::string log = capture_stdout([&]() {
        mlma_grm::assemble(geno.data(), grm.data(), grm_n, sd, false, num_indi, num_marker);
    });
    if (!check(log == "\nCalculating the genetic relationship matrix (GRM) ... \n",
               "MLMA GRM zero-scale log differs")) return false;

    const std::vector<float> expected_counts{2.0f, 2.0f, 2.0f};
    if (!equals(lower_triangle(grm_n, num_indi), expected_counts, "MLMA GRM zero-scale counts differ")) {
        return false;
    }
    const std::vector<float> expected_lower{0.125f, 0.375f, 1.125f};
    if (!equals(lower_triangle(grm.data(), num_indi), expected_lower,
                "MLMA GRM zero-scale lower triangle differs")) return false;

    if (!check(sd[0] == 0.0 && sd[1] == 0.5, "MLMA GRM zero-scale reciprocal differs")) {
        return false;
    }
    const std::vector<float> expected_geno{
        0.0f,
        0.25f,
        0.0f,
        0.75f,
    };
    return equals(geno, expected_geno, "MLMA GRM zero-scale centered genotypes differ");
}

} // namespace

int main() {
    return test_assemble(false) && test_assemble(true) && test_zero_scale() ? 0 : 1;
}
