#include "analysis/reml/REMLBending.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

class Capture {
  public:
    Capture() : saved_(std::cout.rdbuf(stream_.rdbuf())) {
    }
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(saved_);
    }
    std::string str() const {
        return stream_.str();
    }

  private:
    std::ostringstream stream_;
    std::streambuf* saved_;
};

template <typename Callback>
std::string capture_stdout(Callback callback) {
    Capture capture;
    callback();
    return capture.str();
}

const char* const main_log =
    "Bending the GRM(s) to be positive-definite (may take a while if there are multiple GRMs)...\n";

template <typename Scalar>
using Matrix = reml_bending::Matrix<Scalar>;

template <typename Scalar>
Matrix<Scalar> make_matrix(double a00, double a01, double a10, double a11) {
    Matrix<Scalar> result(2, 2);
    result << static_cast<Scalar>(a00), static_cast<Scalar>(a01),
        static_cast<Scalar>(a10), static_cast<Scalar>(a11);
    return result;
}

template <typename Scalar>
Matrix<Scalar> prefilled_matrix() {
    Matrix<Scalar> result(3, 3);
    result << static_cast<Scalar>(1.0), static_cast<Scalar>(2.0), static_cast<Scalar>(3.0),
        static_cast<Scalar>(4.0), static_cast<Scalar>(5.0), static_cast<Scalar>(6.0),
        static_cast<Scalar>(7.0), static_cast<Scalar>(8.0), static_cast<Scalar>(9.0);
    return result;
}

template <typename Scalar>
bool bitwise_equal(const Matrix<Scalar>& left, const Matrix<Scalar>& right) {
    return left.rows() == right.rows() && left.cols() == right.cols() &&
           std::memcmp(left.data(), right.data(),
                       sizeof(Scalar) * static_cast<std::size_t>(left.size())) == 0;
}

std::size_t count_occurrences(const std::string& text,
                              const std::string& needle) {
    std::size_t count = 0;
    for (std::size_t position = text.find(needle);
         position != std::string::npos;
         position = text.find(needle, position + needle.size())) {
        count++;
    }
    return count;
}

template <typename Scalar>
bool expect_cleared(const Matrix<Scalar>& matrix, const std::string& label) {
    return check(matrix.rows() == 0 && matrix.cols() == 0,
                 label + " was not cleared to 0x0");
}

template <typename Scalar>
double max_difference(const Matrix<Scalar>& actual, const double expected[2][2]) {
    double difference = 0.0;
    for (Eigen::Index row = 0; row < 2; row++) {
        for (Eigen::Index column = 0; column < 2; column++) {
            difference = std::max(difference,
                                  std::abs(static_cast<double>(actual(row, column)) - expected[row][column]));
        }
    }
    return difference;
}

// Indices are non-contiguous: entry 2 is the first genetic component, entry 0
// is a positive-definite second genetic component and entry 1 is a residual
// decoy that must never be touched. For diag(-1, 2), bendEigenvalues computes
// S=-1, P=1 and W=1/0.05+1=21, so eigenvalue -1 becomes 0, eigenvalue 2 is
// unchanged, and the final mean correction rescales the post-bend mean 1.0 to
// the original mean 0.5, leaving {0, 1}. Reconstructing the diagonal matrix
// therefore yields diag(0, 1).
template <typename Scalar>
bool test_noncontiguous_components(double tolerance) {
    std::vector<Matrix<Scalar>> components;
    components.push_back(make_matrix<Scalar>(2.0, 0.5, 0.5, 1.5));
    components.push_back(make_matrix<Scalar>(4.0, 0.25, 0.25, 3.0));
    components.push_back(make_matrix<Scalar>(-1.0, 0.0, 0.0, 2.0));
    const Matrix<Scalar> original_second_genetic = components[0];
    const Matrix<Scalar> original_residual = components[1];

    const std::vector<int> indices = {2, 0, 1};
    Matrix<Scalar> inverse_v = prefilled_matrix<Scalar>();
    Matrix<Scalar> projection = prefilled_matrix<Scalar>();

    const std::string log = capture_stdout([&]() {
        reml_bending::bend_components(components, indices, 0.05, inverse_v,
                                      projection);
    });

    const std::string expected_log =
        std::string(main_log) + "Bending the 1th GRM completed.\n";
    bool ok = check(log == expected_log,
                    "non-contiguous log differs from the exact expected log");
    ok = check(count_occurrences(log, "Bending the ") == 2,
               "non-contiguous log contains a component-value message") &&
         ok;
    ok = expect_cleared(inverse_v, "non-contiguous inverseV") && ok;
    ok = expect_cleared(projection, "non-contiguous projection") && ok;

    const double expected_bent[2][2] = {{0.0, 0.0}, {0.0, 1.0}};
    ok = check(max_difference(components[2], expected_bent) < tolerance,
               "diag(-1,2) was not reconstructed as diag(0,1)") &&
         ok;
    ok = check(bitwise_equal(components[0], original_second_genetic),
               "positive-definite second genetic component changed") &&
         ok;
    ok = check(bitwise_equal(components[1], original_residual),
               "residual decoy component changed") &&
         ok;
    return ok;
}

// Both selected components are positive definite, so no reconstruction may
// happen even though the residual decoy is indefinite and the same index order
// is used.
template <typename Scalar>
bool test_all_positive() {
    std::vector<Matrix<Scalar>> components;
    components.push_back(make_matrix<Scalar>(2.0, 0.5, 0.5, 1.5));
    components.push_back(make_matrix<Scalar>(-5.0, 0.0, 0.0, 4.0));
    components.push_back(make_matrix<Scalar>(3.0, -0.25, -0.25, 2.0));
    const std::vector<Matrix<Scalar>> original = components;

    const std::vector<int> indices = {2, 0, 1};
    Matrix<Scalar> inverse_v = prefilled_matrix<Scalar>();
    Matrix<Scalar> projection = prefilled_matrix<Scalar>();

    const std::string log = capture_stdout([&]() {
        reml_bending::bend_components(components, indices, 0.05, inverse_v,
                                      projection);
    });

    bool ok = check(log == main_log,
                    "all-positive log differs from the main log only");
    ok = check(count_occurrences(log, "Bending the ") == 1,
               "all-positive log contains a completion message") &&
         ok;
    ok = expect_cleared(inverse_v, "all-positive inverseV") && ok;
    ok = expect_cleared(projection, "all-positive projection") && ok;
    for (std::size_t i = 0; i < components.size(); i++) {
        ok = check(bitwise_equal(components[i], original[i]),
                   "all-positive component " + std::to_string(i) + " changed") &&
             ok;
    }
    return ok;
}

template <typename Scalar>
bool run_all(double tolerance) {
    return test_noncontiguous_components<Scalar>(tolerance) &&
           test_all_positive<Scalar>();
}

} // namespace

int main() {
    bool passed = true;
    if (!run_all<float>(2e-5)) {
        std::cerr << "float REML bending components checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<double>(1e-12)) {
        std::cerr << "double REML bending components checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
