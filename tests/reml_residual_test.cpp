#include "analysis/REMLResidual.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string &message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template<typename Scalar>
bool expectDiagonal(const REMLResidual::Matrix<Scalar> &actual,
                    const std::vector<double> &expected,
                    const std::string &label) {
    const int size = static_cast<int>(expected.size());
    bool ok = check(actual.rows() == size && actual.cols() == size,
                    label + " is " + std::to_string(actual.rows()) + "x"
                        + std::to_string(actual.cols()) + ", expected "
                        + std::to_string(size) + "x" + std::to_string(size));
    const int common = std::min(static_cast<int>(actual.rows()),
                                static_cast<int>(actual.cols()));
    for(int i = 0; i < common; i++) {
        const double value = static_cast<double>(actual(i, i));
        if(value == expected[i]) continue;
        ok = check(false, label + " diagonal row " + std::to_string(i)
                          + " is " + std::to_string(value) + ", expected "
                          + std::to_string(expected[i]));
    }
    return ok;
}

template<typename Scalar>
bool expectZeroOffDiagonal(const REMLResidual::Matrix<Scalar> &actual,
                           const std::string &label) {
    bool ok = true;
    for(int i = 0; i < static_cast<int>(actual.rows()); i++) {
        for(int j = 0; j < static_cast<int>(actual.cols()); j++) {
            if(i == j || static_cast<double>(actual(i, j)) == 0.0) continue;
            ok = check(false, label + " off-diagonal (" + std::to_string(i)
                              + "," + std::to_string(j) + ") is "
                              + std::to_string(actual(i, j))
                              + ", expected 0");
        }
    }
    return ok;
}

// Row numbers are deliberately not ascending in idRows order: S:B is row 1,
// S:C row 3, S:D row 0 and S:E row 2, so a helper that trusted its input order
// would land on the wrong rows. Records arrive permuted, GHOST:X is unknown and
// skipped, and S:E appears twice so the later 1.5 must replace the earlier 3.5.
// The remaining weights are -2.25, 0.0 and 0.75: inverting them would turn the
// zero into infinity while normalizing or recentering would move all of them.
template<typename Scalar>
bool testWeightedResidual() {
    std::map<std::string, int> idRows;
    idRows["S:D"] = 0;
    idRows["S:B"] = 1;
    idRows["S:E"] = 2;
    idRows["S:C"] = 3;
    const std::vector<std::string> weightIds = {
        "S:E", "GHOST:X", "S:C", "S:D", "S:E", "S:B"};
    const std::vector<double> weights = {3.5, 99.0, 0.0, -2.25, 1.5, 0.75};

    REMLResidual::Matrix<Scalar> residual =
        REMLResidual::Matrix<Scalar>::Identity(4, 4);
    REMLResidual::applyWeights<Scalar>(residual, idRows, weightIds, weights);

    bool ok = expectDiagonal(residual, {-2.25, 0.75, 1.5, 0.0},
                             "weighted residual");
    return expectZeroOffDiagonal(residual, "weighted residual") && ok;
}

}

int main() {
    bool success = true;
    success = testWeightedResidual<float>() && success;
    success = testWeightedResidual<double>() && success;
    if(!success) {
        std::cerr << "analysis.reml_residual failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_residual passed" << std::endl;
    return 0;
}
