#include "analysis/REMLDiagonal.h"

#include <Eigen/Dense>

#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <type_traits>

namespace {

bool check(bool condition, const std::string &message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

class Capture {
public:
    Capture() : previous(std::cout.rdbuf(output.rdbuf())) {}
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(previous);
    }
    std::string str() const { return output.str(); }

private:
    std::ostringstream output;
    std::streambuf *previous;
};

template<typename Scalar>
REMLDiagonal::Matrix<Scalar> fixture() {
    REMLDiagonal::Matrix<Scalar> matrix(3, 3);
    matrix << Scalar(2), Scalar(4), Scalar(6),
              Scalar(4), Scalar(3), Scalar(5),
              Scalar(6), Scalar(5), Scalar(4);
    return matrix;
}

// Row 1 writes (0,1) last and row 2 writes (0,2) and (1,2) last, so each pair
// keeps only the later row's scale: 4/3, 6/4 and 5/4. Dividing by both
// diagonals would instead give 2/3, 3/4 and 5/12.
const double expected[3][3] = {
    {1.0, 4.0 / 3.0, 6.0 / 4.0},
    {4.0 / 3.0, 1.0, 5.0 / 4.0},
    {6.0 / 4.0, 5.0 / 4.0, 1.0}};

template<typename Scalar>
bool expectNormalized(const REMLDiagonal::Matrix<Scalar> &matrix,
                      const std::string &label) {
    const double tolerance =
        static_cast<double>(std::numeric_limits<Scalar>::epsilon()) * 16.0;
    bool ok = check(matrix.rows() == 3 && matrix.cols() == 3,
                    label + " is " + std::to_string(matrix.rows()) + "x"
                        + std::to_string(matrix.cols()) + ", expected 3x3");
    for(int i = 0; i < 3; i++) {
        ok = check(matrix(i, i) == Scalar(1),
                   label + " diagonal row " + std::to_string(i) + " is "
                       + std::to_string(static_cast<double>(matrix(i, i)))
                       + ", expected exactly 1") && ok;
        for(int j = 0; j < 3; j++) {
            const double actual = static_cast<double>(matrix(i, j));
            ok = check(std::abs(actual - expected[i][j]) <= tolerance,
                       label + " entry (" + std::to_string(i) + ","
                           + std::to_string(j) + ") is "
                           + std::to_string(actual) + ", expected "
                           + std::to_string(expected[i][j])) && ok;
        }
    }
    return ok;
}

template<typename Scalar>
bool testNormalization() {
    const std::string label = std::is_same<Scalar, float>::value
        ? "float GRM" : "double GRM";

    REMLDiagonal::Matrix<Scalar> first = fixture<Scalar>();
    std::string log;
    {
        Capture capture;
        REMLDiagonal::normalizeToUnitDiagonal(first);
        log = capture.str();
    }
    bool ok = check(log == "Mean of diagonal elements of the GRM = 3\n",
                    label + " pre-mutation mean log is \"" + log
                        + "\", expected \"Mean of diagonal elements of the GRM = 3\\n\"");
    ok = expectNormalized(first, label) && ok;

    REMLDiagonal::Matrix<Scalar> second = fixture<Scalar>();
    {
        Capture capture;
        REMLDiagonal::normalizeToUnitDiagonal(second);
    }
    for(int i = 0; i < 3; i++) {
        for(int j = 0; j < 3; j++) {
            ok = check(first(i, j) == second(i, j),
                       label + " repeated normalization changed entry ("
                           + std::to_string(i) + "," + std::to_string(j) + ")")
                && ok;
        }
    }
    return ok;
}

}

int main() {
    bool success = true;
    success = testNormalization<float>() && success;
    success = testNormalization<double>() && success;
    if(!success) {
        std::cerr << "analysis.reml_diagonal failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_diagonal passed" << std::endl;
    return 0;
}
