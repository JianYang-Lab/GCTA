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
std::string captureStdout(Callback callback) {
    Capture capture;
    callback();
    return capture.str();
}

const char* const mainLog =
    "Bending the GRM(s) to be positive-definite (may take a while if there are multiple GRMs)...\n";

template <typename Scalar>
using Matrix = REMLBending::Matrix<Scalar>;

template <typename Scalar>
Matrix<Scalar> makeMatrix(double a00, double a01, double a10, double a11) {
    Matrix<Scalar> result(2, 2);
    result << static_cast<Scalar>(a00), static_cast<Scalar>(a01),
        static_cast<Scalar>(a10), static_cast<Scalar>(a11);
    return result;
}

template <typename Scalar>
Matrix<Scalar> prefilledMatrix() {
    Matrix<Scalar> result(3, 3);
    result << static_cast<Scalar>(1.0), static_cast<Scalar>(2.0), static_cast<Scalar>(3.0),
        static_cast<Scalar>(4.0), static_cast<Scalar>(5.0), static_cast<Scalar>(6.0),
        static_cast<Scalar>(7.0), static_cast<Scalar>(8.0), static_cast<Scalar>(9.0);
    return result;
}

template <typename Scalar>
bool bitwiseEqual(const Matrix<Scalar>& left, const Matrix<Scalar>& right) {
    return left.rows() == right.rows() && left.cols() == right.cols() &&
           std::memcmp(left.data(), right.data(),
                       sizeof(Scalar) * static_cast<std::size_t>(left.size())) == 0;
}

std::size_t countOccurrences(const std::string& text,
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
bool expectCleared(const Matrix<Scalar>& matrix, const std::string& label) {
    return check(matrix.rows() == 0 && matrix.cols() == 0,
                 label + " was not cleared to 0x0");
}

template <typename Scalar>
double maxDifference(const Matrix<Scalar>& actual, const double expected[2][2]) {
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
bool testNoncontiguousComponents(double tolerance) {
    std::vector<Matrix<Scalar>> components;
    components.push_back(makeMatrix<Scalar>(2.0, 0.5, 0.5, 1.5));
    components.push_back(makeMatrix<Scalar>(4.0, 0.25, 0.25, 3.0));
    components.push_back(makeMatrix<Scalar>(-1.0, 0.0, 0.0, 2.0));
    const Matrix<Scalar> originalSecondGenetic = components[0];
    const Matrix<Scalar> originalResidual = components[1];

    const std::vector<int> indices = {2, 0, 1};
    Matrix<Scalar> inverseV = prefilledMatrix<Scalar>();
    Matrix<Scalar> projection = prefilledMatrix<Scalar>();

    const std::string log = captureStdout([&]() {
        REMLBending::bendComponents(components, indices, 0.05, inverseV,
                                    projection);
    });

    const std::string expectedLog =
        std::string(mainLog) + "Bending the 1th GRM completed.\n";
    bool ok = check(log == expectedLog,
                    "non-contiguous log differs from the exact expected log");
    ok = check(countOccurrences(log, "Bending the ") == 2,
               "non-contiguous log contains a component-value message") &&
         ok;
    ok = expectCleared(inverseV, "non-contiguous inverseV") && ok;
    ok = expectCleared(projection, "non-contiguous projection") && ok;

    const double expectedBent[2][2] = {{0.0, 0.0}, {0.0, 1.0}};
    ok = check(maxDifference(components[2], expectedBent) < tolerance,
               "diag(-1,2) was not reconstructed as diag(0,1)") &&
         ok;
    ok = check(bitwiseEqual(components[0], originalSecondGenetic),
               "positive-definite second genetic component changed") &&
         ok;
    ok = check(bitwiseEqual(components[1], originalResidual),
               "residual decoy component changed") &&
         ok;
    return ok;
}

// Both selected components are positive definite, so no reconstruction may
// happen even though the residual decoy is indefinite and the same index order
// is used.
template <typename Scalar>
bool testAllPositive() {
    std::vector<Matrix<Scalar>> components;
    components.push_back(makeMatrix<Scalar>(2.0, 0.5, 0.5, 1.5));
    components.push_back(makeMatrix<Scalar>(-5.0, 0.0, 0.0, 4.0));
    components.push_back(makeMatrix<Scalar>(3.0, -0.25, -0.25, 2.0));
    const std::vector<Matrix<Scalar>> original = components;

    const std::vector<int> indices = {2, 0, 1};
    Matrix<Scalar> inverseV = prefilledMatrix<Scalar>();
    Matrix<Scalar> projection = prefilledMatrix<Scalar>();

    const std::string log = captureStdout([&]() {
        REMLBending::bendComponents(components, indices, 0.05, inverseV,
                                    projection);
    });

    bool ok = check(log == mainLog,
                    "all-positive log differs from the main log only");
    ok = check(countOccurrences(log, "Bending the ") == 1,
               "all-positive log contains a completion message") &&
         ok;
    ok = expectCleared(inverseV, "all-positive inverseV") && ok;
    ok = expectCleared(projection, "all-positive projection") && ok;
    for (std::size_t i = 0; i < components.size(); i++) {
        ok = check(bitwiseEqual(components[i], original[i]),
                   "all-positive component " + std::to_string(i) + " changed") &&
             ok;
    }
    return ok;
}

template <typename Scalar>
bool runAll(double tolerance) {
    return testNoncontiguousComponents<Scalar>(tolerance) &&
           testAllPositive<Scalar>();
}

} // namespace

int main() {
    bool passed = true;
    if (!runAll<float>(2e-5)) {
        std::cerr << "float REML bending components checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<double>(1e-12)) {
        std::cerr << "double REML bending components checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
