#include "analysis/REMLInversion.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <iostream>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
using Matrix = REMLInversion::Matrix<Scalar>;

template <typename Scalar>
using Vector = REMLInversion::Vector<Scalar>;

template <typename Scalar>
Matrix<Scalar> makeMatrix(std::initializer_list<std::initializer_list<double>> rows) {
    const int rowCount = static_cast<int>(rows.size());
    const int columnCount = rowCount == 0 ? 0 : static_cast<int>(rows.begin()->size());
    Matrix<Scalar> result(rowCount, columnCount);
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double value : values) result(row, column++) = static_cast<Scalar>(value);
        row++;
    }
    return result;
}

template <typename Scalar>
bool checkMatrix(const Matrix<Scalar>& actual, const Matrix<Scalar>& expected,
                 double tolerance, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            if (std::abs(static_cast<double>(actual(i, j)) -
                         static_cast<double>(expected(i, j))) >= tolerance) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actual(i, j) << " != " << expected(i, j) << std::endl;
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool checkMatrixRelative(const Matrix<Scalar>& actual, const Matrix<Scalar>& expected,
                         double tolerance, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            const double actualValue = static_cast<double>(actual(i, j));
            const double expectedValue = static_cast<double>(expected(i, j));
            const double scale = std::max(1.0, std::abs(expectedValue));
            if (std::abs(actualValue - expectedValue) > tolerance * scale) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actual(i, j) << " != " << expected(i, j) << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool checkClose(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

template <typename Scalar>
bool testSingleComponent(double tolerance) {
    const int sampleCount = 3;
    const std::vector<Matrix<Scalar>> components{
        Matrix<Scalar>::Zero(sampleCount, sampleCount),
        makeMatrix<Scalar>({{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 2.0}})};
    Vector<Scalar> variance(1);
    variance[0] = static_cast<Scalar>(2.5);

    REMLInversion::Policy policy;
    policy.method = 5;
    policy.diagonalAdjustment = 2;
    policy.diagonalMultiplier = 0.37;

    Matrix<Scalar> inverse;
    double logdet = -123.0;
    if (!check(REMLInversion::invertV(components, {1}, sampleCount, variance, policy,
                                      inverse, logdet),
               "single-component shortcut failed")) return false;

    Matrix<Scalar> expected = Matrix<Scalar>::Zero(sampleCount, sampleCount);
    expected.diagonal() = Vector<Scalar>::Constant(
        sampleCount, static_cast<Scalar>(1.0 / static_cast<double>(variance[0])));
    if (!checkMatrix(inverse, expected, tolerance,
                     "single-component inverse bypasses the policy") ||
        !checkClose(logdet, static_cast<double>(sampleCount * std::log(variance[0])),
                    tolerance, "single-component logdet differs")) return false;
    return true;
}

template <typename Scalar>
bool testNonContiguousComponents(double tolerance) {
    const int sampleCount = 3;
    const std::vector<Matrix<Scalar>> components{
        makeMatrix<Scalar>({{4.0, 0.5, 0.0}, {0.5, 3.0, 0.25}, {0.0, 0.25, 2.0}}),
        makeMatrix<Scalar>({{10.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 10.0}}),
        makeMatrix<Scalar>({{1.0, 0.1, 0.0}, {0.1, 1.0, 0.0}, {0.0, 0.0, 0.5}})};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.75), static_cast<Scalar>(0.4);

    REMLInversion::Policy policy;
    policy.method = 0;

    Matrix<Scalar> inverse;
    double logdet = 0.0;
    if (!check(REMLInversion::invertV(components, {0, 2}, sampleCount, variance, policy,
                                      inverse, logdet),
               "non-contiguous component inversion failed")) return false;

    const Matrix<Scalar> total = components[0] * variance[0] +
                                 components[2] * variance[1];
    const Matrix<Scalar> expected = total.inverse();
    const double expectedLogdet = std::log(std::abs(total.determinant()));
    if (!checkMatrix(inverse, expected, tolerance,
                     "non-contiguous component inverse differs") ||
        !checkClose(logdet, expectedLogdet, tolerance,
                    "non-contiguous component logdet differs")) return false;
    return true;
}

template <typename Scalar>
bool testSingularWithoutAdjustment() {
    const int sampleCount = 4;
    const std::vector<Matrix<Scalar>> components{
        Matrix<Scalar>::Ones(sampleCount, sampleCount),
        Matrix<Scalar>::Zero(sampleCount, sampleCount)};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(1.0), static_cast<Scalar>(1.0);

    REMLInversion::Policy policy;
    policy.method = 0;
    policy.diagonalAdjustment = 0;

    Matrix<Scalar> inverse;
    const double previousLogdet = 77.5;
    double logdet = previousLogdet;
    if (!check(!REMLInversion::invertV(components, {0, 1}, sampleCount, variance, policy,
                                       inverse, logdet),
               "singular matrix without adjustment was accepted")) return false;
    if (!check(logdet == previousLogdet,
               "singular matrix without adjustment changed the previous logdet")) return false;
    return true;
}

template <typename Scalar>
Matrix<Scalar> adjustmentFixture() {
    const int sampleCount = 16;
    Matrix<Scalar> component = Matrix<Scalar>::Zero(sampleCount, sampleCount);
    const double diagonal[sampleCount] = {
        -0.1, -0.2, 100.0, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20,
        1e-20, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20};
    for (int i = 0; i < sampleCount; i++) {
        component(i, i) = static_cast<Scalar>(diagonal[i]);
    }
    return component;
}

template <typename Scalar>
bool testDiagonalAdjustment(double tolerance, double multiplier) {
    const int sampleCount = 16;
    const Matrix<Scalar> component = adjustmentFixture<Scalar>();
    const std::vector<Matrix<Scalar>> components{
        component, Matrix<Scalar>::Zero(sampleCount, sampleCount)};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(1.0), static_cast<Scalar>(0.0);

    REMLInversion::Policy policy;
    policy.method = 0;
    policy.diagonalAdjustment = 1;
    policy.diagonalMultiplier = multiplier;

    Matrix<Scalar> inverse;
    double logdet = 0.0;
    if (!check(REMLInversion::invertV(components, {0, 1}, sampleCount, variance, policy,
                                      inverse, logdet),
               "diagonal adjustment inversion failed")) return false;

    Scalar mean = 0.0;
    for (int i = 0; i < sampleCount; i++) mean += component(i, i);
    mean /= static_cast<Scalar>(sampleCount);
    const double delta = static_cast<double>(mean) * multiplier;

    Matrix<Scalar> expected = Matrix<Scalar>::Zero(sampleCount, sampleCount);
    double expectedLogdet = 0.0;
    for (int i = 0; i < sampleCount; i++) {
        const double adjusted = static_cast<double>(component(i, i)) + delta;
        expected(i, i) = static_cast<Scalar>(1.0 / adjusted);
        expectedLogdet += std::log(std::abs(adjusted));
    }
    if (!checkMatrixRelative(inverse, expected, tolerance,
                             "diagonal adjustment inverse differs") ||
        !checkClose(logdet, expectedLogdet, tolerance,
                    "diagonal adjustment logdet differs")) return false;
    return true;
}

template <typename Scalar>
bool testZeroMultiplier() {
    const int sampleCount = 16;
    const std::vector<Matrix<Scalar>> components{
        adjustmentFixture<Scalar>(), Matrix<Scalar>::Zero(sampleCount, sampleCount)};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(1.0), static_cast<Scalar>(0.0);

    REMLInversion::Policy policy;
    policy.method = 0;
    policy.diagonalAdjustment = 1;
    policy.diagonalMultiplier = 0.0;

    Matrix<Scalar> inverse;
    const double previousLogdet = 31.25;
    double logdet = previousLogdet;
    if (!check(!REMLInversion::invertV(components, {0, 1}, sampleCount, variance, policy,
                                       inverse, logdet),
               "zero multiplier adjusted a singular matrix")) return false;
    if (!check(logdet == previousLogdet,
               "zero multiplier changed the previous logdet")) return false;
    return true;
}

template <typename Scalar>
bool testBendFallback(double tolerance) {
    const int sampleCount = 16;
    const Matrix<Scalar> component = adjustmentFixture<Scalar>();
    const std::vector<Matrix<Scalar>> components{
        component, Matrix<Scalar>::Zero(sampleCount, sampleCount)};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(1.0), static_cast<Scalar>(0.0);

    REMLInversion::Policy policy;
    policy.method = 0;
    policy.diagonalAdjustment = 2;
    policy.diagonalMultiplier = 0.05;

    Matrix<Scalar> inverse;
    const double previousLogdet = 456.75;
    double logdet = previousLogdet;
    if (!check(REMLInversion::invertV(components, {0, 1}, sampleCount, variance, policy,
                                      inverse, logdet),
               "bend fallback inversion failed")) return false;
    if (!check(logdet == previousLogdet,
               "bend fallback changed the previous logdet")) return false;

    // Closed-form bending of a diagonal matrix. SelfAdjointEigenSolver reports
    // eigenvalues in ascending order, so the last negative magnitude is the
    // largest negative value.
    const double originalMean = static_cast<double>(component.diagonal().mean());
    double negativeSum = 0.0;
    double largestNegative = 0.0;
    bool haveNegative = false;
    for (int i = 0; i < sampleCount; i++) {
        const double value = static_cast<double>(component(i, i));
        if (value >= 0.0) continue;
        negativeSum += value;
        largestNegative = haveNegative ? std::max(largestNegative, value) : value;
        haveNegative = true;
    }
    const double negativeMagnitude = -largestNegative;
    const double weight = negativeSum * negativeSum / policy.diagonalMultiplier + 1.0;
    std::vector<double> bent(static_cast<size_t>(sampleCount));
    double bentMean = 0.0;
    for (int i = 0; i < sampleCount; i++) {
        const double value = static_cast<double>(component(i, i));
        if (value < 0.0) {
            bent[static_cast<size_t>(i)] = negativeMagnitude *
                                           (negativeSum - value) * (negativeSum - value) / weight;
        } else {
            bent[static_cast<size_t>(i)] = value;
        }
        bentMean += bent[static_cast<size_t>(i)];
    }
    bentMean /= static_cast<double>(sampleCount);

    Matrix<Scalar> expected = Matrix<Scalar>::Zero(sampleCount, sampleCount);
    for (int i = 0; i < sampleCount; i++) {
        const double eigenvalue = bent[static_cast<size_t>(i)] * originalMean / bentMean;
        expected(i, i) = static_cast<Scalar>(1.0 / eigenvalue);
    }
    return checkMatrixRelative(inverse, expected, tolerance,
                               "bend fallback reconstruction differs");
}

template <typename Scalar>
bool testProjection(const Matrix<Scalar>& covariates, const REMLInversion::Policy& policy,
                    double tolerance) {
    const Matrix<Scalar> inverseV = makeMatrix<Scalar>(
        {{4.0, 1.0, 0.5}, {1.0, 3.0, 0.25}, {0.5, 0.25, 2.0}});

    Matrix<Scalar> inverseVX;
    Matrix<Scalar> inverseXtVX;
    Matrix<Scalar> projection;
    const double logdet = REMLInversion::invertP(inverseV, covariates, policy,
                                                 inverseVX, inverseXtVX, projection);

    const Matrix<Scalar> expectedInverseVX = inverseV * covariates;
    const Matrix<Scalar> expectedInverseXtVX = covariates.transpose() * expectedInverseVX;
    const Matrix<Scalar> expectedInverseXtVXInverse = expectedInverseXtVX.inverse();
    const Matrix<Scalar> expectedProjection = inverseV -
                                              expectedInverseVX * expectedInverseXtVXInverse * expectedInverseVX.transpose();
    const double expectedLogdet = std::log(std::abs(expectedInverseXtVX.determinant()));

    if (!checkMatrix(inverseVX, expectedInverseVX, tolerance,
                     "inverseV * covariates differs") ||
        !checkMatrix(inverseXtVX, expectedInverseXtVXInverse, tolerance,
                     "inverse XtVX differs") ||
        !checkMatrix(projection, expectedProjection, tolerance,
                     "projection differs") ||
        !checkClose(logdet, expectedLogdet, tolerance,
                    "projection logdet differs")) return false;

    const Matrix<Scalar> variance = inverseV.inverse();
    const Matrix<Scalar> projected = projection * variance * projection;
    const Matrix<Scalar> projectedCovariates = projection * covariates;
    const Matrix<Scalar> zero = Matrix<Scalar>::Zero(projection.rows(), covariates.cols());
    if (!checkMatrix(projected, projection, tolerance,
                     "projection is not idempotent in the V metric") ||
        !checkMatrix(projectedCovariates, zero, tolerance,
                     "projection does not annihilate covariates")) return false;
    return true;
}

template <typename Scalar>
bool testProjections(double tolerance) {
    const Matrix<Scalar> oneCovariate = makeMatrix<Scalar>({{1.0}, {2.0}, {-1.0}});
    REMLInversion::Policy policy;
    if (!testProjection(oneCovariate, policy, tolerance)) return false;

    const Matrix<Scalar> twoCovariates =
        makeMatrix<Scalar>({{1.0, 0.0}, {1.0, 1.0}, {1.0, -1.0}});
    policy.method = 2;
    policy.diagonalAdjustment = 2;
    policy.diagonalMultiplier = 0.37;
    return testProjection(twoCovariates, policy, tolerance);
}

template <typename Scalar>
bool runAll(double tolerance) {
    return testSingleComponent<Scalar>(tolerance) &&
           testNonContiguousComponents<Scalar>(tolerance) &&
           testSingularWithoutAdjustment<Scalar>() &&
           testDiagonalAdjustment<Scalar>(tolerance, 0.05) &&
           testDiagonalAdjustment<Scalar>(tolerance, 0.01) &&
           testZeroMultiplier<Scalar>() &&
           testBendFallback<Scalar>(tolerance) &&
           testProjections<Scalar>(tolerance);
}

} // namespace

int main() {
    bool passed = true;
    if (!runAll<float>(2e-4)) {
        std::cerr << "float REML inversion checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<double>(1e-11)) {
        std::cerr << "double REML inversion checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
