#include "analysis/reml/REMLBending.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
using Vector = REMLBending::Vector<Scalar>;

template <typename Scalar>
Vector<Scalar> makeVector(std::initializer_list<double> values) {
    Vector<Scalar> result(static_cast<Eigen::Index>(values.size()));
    Eigen::Index index = 0;
    for (double value : values) result[index++] = static_cast<Scalar>(value);
    return result;
}

template <typename Scalar>
bool bitwiseEqual(const Vector<Scalar>& left, const Vector<Scalar>& right) {
    return left.size() == right.size() &&
           std::memcmp(left.data(), right.data(),
                       sizeof(Scalar) * static_cast<size_t>(left.size())) == 0;
}

template <typename Scalar>
double maxDifference(const Vector<Scalar>& actual, const std::vector<double>& expected) {
    double difference = 0.0;
    for (Eigen::Index i = 0; i < actual.size(); i++) {
        difference = std::max(difference,
                              std::abs(static_cast<double>(actual[i]) - expected[static_cast<size_t>(i)]));
    }
    return difference;
}

template <typename Scalar>
double maxDifference(const Vector<Scalar>& left, const Vector<Scalar>& right) {
    double difference = 0.0;
    for (Eigen::Index i = 0; i < left.size(); i++) {
        difference = std::max(difference,
                              std::abs(static_cast<double>(left[i]) - static_cast<double>(right[i])));
    }
    return difference;
}

// Closed-form oracle written independently of the implementation. With
// accumulate set, lastNegative accumulates the magnitudes (the wrong behaviour); the
// implementation overwrites lastNegative with the last negative magnitude.
std::vector<double> expectedBend(const std::vector<double>& seed, double diagonalScale,
                                 bool accumulate) {
    double evalMean = 0.0;
    for (double value : seed) evalMean += value;
    evalMean /= static_cast<double>(seed.size());

    double negativeSum = 0.0, lastNegative = 0.0;
    for (double value : seed) {
        if (value >= 0.0) continue;
        negativeSum += value;
        lastNegative = accumulate ? lastNegative - value : -value;
    }
    const double bendWeight = negativeSum * negativeSum / diagonalScale + 1.0;

    std::vector<double> result = seed;
    for (double& value : result) {
        if (value >= 0.0) continue;
        value = lastNegative * (negativeSum - value) * (negativeSum - value) / bendWeight;
    }

    double bentMean = 0.0;
    for (double value : result) bentMean += value;
    bentMean /= static_cast<double>(result.size());
    for (double& value : result) value *= evalMean / bentMean;
    return result;
}

template <typename Scalar>
Scalar nextUp(Scalar value) {
    return std::nextafter(value, std::numeric_limits<Scalar>::infinity());
}

template <typename Scalar>
Scalar nextDown(Scalar value) {
    return std::nextafter(value, -std::numeric_limits<Scalar>::infinity());
}

template <typename Scalar>
bool testNoBend() {
    const Vector<Scalar> original = makeVector<Scalar>({0.5, 2.0, 1e-5});
    Vector<Scalar> eval = original;
    if (!check(!REMLBending::bendEigenvalues(eval, 0.05),
               "positive-definite spectrum was reported as bent")) return false;
    return check(bitwiseEqual(eval, original), "positive-definite spectrum changed");
}

template <typename Scalar>
bool testThreshold() {
    const double threshold = 1e-6;
    const auto literal = static_cast<Scalar>(threshold);

    // The comparison uses the double literal 1e-6. A float value equal to
    // 1e-6 is already above that threshold, so only the double instantiation
    // can exercise exact equality; the largest Scalar not above the threshold
    // is used below for both precision modes.
    {
        Vector<Scalar> eval = makeVector<Scalar>({static_cast<double>(literal), 2.0});
        const Vector<Scalar> original = eval;
        const bool expected = !(static_cast<double>(literal) > threshold);
        if (!check(REMLBending::bendEigenvalues(eval, 0.05) == expected,
                   "value equal to 1e-6 was classified incorrectly")) return false;
        if (expected && !check(bitwiseEqual(eval, original),
                               "threshold-only bend changed the spectrum")) return false;
    }

    Scalar atThreshold = literal;
    if (static_cast<double>(atThreshold) > threshold) atThreshold = nextDown(atThreshold);

    {
        Vector<Scalar> eval = makeVector<Scalar>({static_cast<double>(atThreshold), 2.0});
        const Vector<Scalar> original = eval;
        if (!check(REMLBending::bendEigenvalues(eval, 0.05),
                   "largest minimum not above 1e-6 was not bent") ||
            !check(bitwiseEqual(eval, original),
                   "bend without negatives changed the spectrum")) return false;
    }

    {
        Vector<Scalar> eval = makeVector<Scalar>({static_cast<double>(nextDown(atThreshold)), 2.0});
        if (!check(REMLBending::bendEigenvalues(eval, 0.05),
                   "minimum below 1e-6 was not bent")) return false;
    }

    {
        Vector<Scalar> eval = makeVector<Scalar>({static_cast<double>(nextUp(atThreshold)), 2.0});
        const Vector<Scalar> original = eval;
        if (!check(!REMLBending::bendEigenvalues(eval, 0.05),
                   "minimum above 1e-6 was bent") ||
            !check(bitwiseEqual(eval, original), "rejected spectrum changed")) return false;
    }
    return true;
}

template <typename Scalar>
bool testZeroWithoutNegatives() {
    const Vector<Scalar> original = makeVector<Scalar>({0.0, 0.5, 2.0});
    Vector<Scalar> eval = original;
    if (!check(REMLBending::bendEigenvalues(eval, 0.05),
               "zero minimum without negatives was not bent")) return false;
    return check(bitwiseEqual(eval, original), "zero minimum without negatives changed");
}

template <typename Scalar>
bool testMixed(double tolerance, double diagonalScale) {
    const std::vector<double> seed{-1.0, -0.25, -3.0, 0.5};
    Vector<Scalar> eval = makeVector<Scalar>({-1.0, -0.25, -3.0, 0.5});
    if (!check(REMLBending::bendEigenvalues(eval, diagonalScale),
               "mixed spectrum was not bent")) return false;

    const std::vector<double> expected = expectedBend(seed, diagonalScale, false);
    if (!check(maxDifference(eval, expected) < tolerance,
               "mixed spectrum differs from the closed-form result")) return false;

    const std::vector<double> accumulated = expectedBend(seed, diagonalScale, true);
    if (!check(maxDifference(eval, accumulated) > tolerance,
               "mixed spectrum does not distinguish P overwrite from accumulation") ||
        !check(maxDifference(eval, expected) < maxDifference(eval, accumulated),
               "mixed spectrum is not closer to overwrite P than accumulated P")) return false;

    double originalMean = 0.0;
    for (double value : seed) originalMean += value;
    originalMean /= static_cast<double>(seed.size());
    double actualMean = 0.0;
    for (Eigen::Index i = 0; i < eval.size(); i++) actualMean += static_cast<double>(eval[i]);
    actualMean /= static_cast<double>(eval.size());
    return check(std::abs(actualMean - originalMean) < tolerance, "mean was not preserved");
}

template <typename Scalar>
bool testScaleSensitivity(double tolerance) {
    Vector<Scalar> narrow = makeVector<Scalar>({-1.0, -0.25, -3.0, 0.5});
    Vector<Scalar> wide = makeVector<Scalar>({-1.0, -0.25, -3.0, 0.5});
    if (!check(REMLBending::bendEigenvalues(narrow, 0.01),
               "mixed spectrum at diagonal scale 0.01 was not bent") ||
        !check(REMLBending::bendEigenvalues(wide, 0.05),
               "mixed spectrum at diagonal scale 0.05 was not bent")) return false;
    return check(maxDifference(narrow, wide) > tolerance,
                 "diagonal scale is not reflected in the bent spectrum");
}

template <typename Scalar>
bool runAll(double tolerance) {
    return testNoBend<Scalar>() &&
           testThreshold<Scalar>() &&
           testZeroWithoutNegatives<Scalar>() &&
           testMixed<Scalar>(tolerance, 0.01) &&
           testMixed<Scalar>(tolerance, 0.05) &&
           testScaleSensitivity<Scalar>(tolerance);
}

} // namespace

int main() {
    bool passed = true;
    if (!runAll<float>(2e-5)) {
        std::cerr << "float REML bending checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<double>(1e-10)) {
        std::cerr << "double REML bending checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
