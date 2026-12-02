#include "analysis/cojo/SBLUP.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected) {
    return std::abs(actual - expected) < 2e-5 * std::max(1.0, std::abs(expected));
}

template <typename Scalar>
bool testPrecision() {
    SBLUP::Vector<Scalar> genotypeVariance(2), Nd(2), referenceGenotypeVariance(2), reportedSampleSize(2), beta(2);
    genotypeVariance << 1.0, 4.0;
    Nd << 10.0, 20.0;
    referenceGenotypeVariance << 1.0, 1.0;
    reportedSampleSize << 10.0, 10.0;
    beta << 1.0, 2.0;
    const std::vector<int> include{0, 1};
    const std::vector<int> chromosomes{1, 1};
    int readCount = 0;
    const SBLUP::StandardizedReader<Scalar> reader = [&readCount](int index) {
        readCount++;
        SBLUP::Vector<Scalar> values(4);
        values.setConstant(index == 0 ? 1.0 : 0.5);
        return values;
    };
    const std::vector<int> nearPositions{1000, 1001};
    const SBLUP::Input<Scalar> input{
        genotypeVariance,
        Nd,
        referenceGenotypeVariance,
        reportedSampleSize,
        beta,
        include,
        chromosomes,
        nearPositions,
        4,
        100,
        1.0,
        reader,
    };
    const SBLUP::Vector<Scalar> joint = SBLUP::estimate(input);
    if (!check(joint.size() == 2, "SBLUP result size differs") ||
        !check(close(joint[0], -290.0 / 21.0) && close(joint[1], 340.0 / 21.0),
               "SBLUP joint estimates differ") ||
        !check(readCount == 3, "SBLUP standardized read count differs")) return false;

    readCount = 0;
    const std::vector<int> farPositions{1000, 10000};
    const SBLUP::Input<Scalar> separated{
        genotypeVariance,
        Nd,
        referenceGenotypeVariance,
        reportedSampleSize,
        beta,
        include,
        chromosomes,
        farPositions,
        4,
        100,
        1.0,
        reader,
    };
    const SBLUP::Vector<Scalar> diagonal = SBLUP::estimate(separated);
    return check(close(diagonal[0], 10.0 / 11.0) && close(diagonal[1], 40.0 / 11.0),
                 "SBLUP window-excluded estimates differ") &&
           check(readCount == 2, "SBLUP window-excluded read count differs");
}

} // namespace

int main() {
    return testPrecision<float>() && testPrecision<double>() ? 0 : 1;
}
