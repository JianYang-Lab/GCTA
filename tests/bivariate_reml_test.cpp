#include "analysis/reml/BivariateREML.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
using Matrix = BivariateREML::Matrix<Scalar>;

template <typename Scalar>
using Vector = BivariateREML::Vector<Scalar>;

template <typename Scalar>
using Sparse = BivariateREML::Sparse<Scalar>;

template <typename Scalar>
using Components = BivariateREML::Components<Scalar>;

using Dense = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>;

template <typename Scalar>
Sparse<Scalar> makeSparse(std::initializer_list<std::initializer_list<double>> rows) {
    Sparse<Scalar> result(static_cast<int>(rows.size()),
                          rows.size() == 0 ? 0 : static_cast<int>(rows.begin()->size()));
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double value : values) {
            if (value != 0.0) result.coeffRef(row, column) = static_cast<Scalar>(value);
            column++;
        }
        row++;
    }
    result.makeCompressed();
    return result;
}

template <typename Scalar>
Dense denseComponent(const Sparse<Scalar>& component) {
    Dense dense = Dense::Zero(component.rows(), component.cols());
    for (int k = 0; k < component.outerSize(); k++) {
        for (typename Sparse<Scalar>::InnerIterator it(component, k); it; ++it) {
            dense(it.row(), it.col()) = static_cast<double>(it.value());
        }
    }
    return dense;
}

// Independent dense V from the selected sparse components, without Eigen's
// sparse matrix product and without the module under test.
template <typename Scalar>
Dense formV(const Components<Scalar>& components,
            const std::vector<int>& componentIndices,
            const Vector<Scalar>& variance) {
    const int sampleCount = components.empty() ? 0 : components[0].rows();
    Dense total = Dense::Zero(sampleCount, sampleCount);
    for (int i = 0; i < static_cast<int>(componentIndices.size()); i++) {
        total += denseComponent(components[componentIndices[i]]) *
                 static_cast<double>(variance[i]);
    }
    return total;
}

Dense minorOf(const Dense& source, int row, int column) {
    Dense minor(source.rows() - 1, source.cols() - 1);
    int minorRow = 0;
    for (int i = 0; i < source.rows(); i++) {
        if (i == row) continue;
        int minorColumn = 0;
        for (int j = 0; j < source.cols(); j++) {
            if (j == column) continue;
            minor(minorRow, minorColumn++) = source(i, j);
        }
        minorRow++;
    }
    return minor;
}

// Laplace cofactor expansion: independent of Eigen's factorisations and of
// LAPACK.
double determinant(const Dense& source) {
    if (source.rows() == 1) return source(0, 0);
    if (source.rows() == 2) {
        return source(0, 0) * source(1, 1) - source(0, 1) * source(1, 0);
    }
    double result = 0.0;
    for (int j = 0; j < source.cols(); j++) {
        const double sign = (j % 2 == 0) ? 1.0 : -1.0;
        result += sign * source(0, j) * determinant(minorOf(source, 0, j));
    }
    return result;
}

Dense inverseByCofactors(const Dense& source) {
    const double det = determinant(source);
    Dense result(source.rows(), source.cols());
    for (int i = 0; i < source.rows(); i++) {
        for (int j = 0; j < source.cols(); j++) {
            const double sign = ((i + j) % 2 == 0) ? 1.0 : -1.0;
            result(j, i) = sign * determinant(minorOf(source, i, j)) / det;
        }
    }
    return result;
}

template <typename Scalar>
bool checkMatrix(const Matrix<Scalar>& actual, const Dense& expected,
                 double tolerance, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            const auto actualValue = static_cast<double>(actual(i, j));
            const double expectedValue = expected(i, j);
            const double scale = std::max(1.0, std::abs(expectedValue));
            if (std::abs(actualValue - expectedValue) > tolerance * scale) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actualValue << " != " << expectedValue << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool checkDense(const Dense& actual, const Dense& expected,
                double tolerance, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "dense matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            const double scale = std::max(1.0, std::abs(expected(i, j)));
            if (std::abs(actual(i, j) - expected(i, j)) > tolerance * scale) {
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

// Fixture for the fixed-correlation component update: 18 symmetric sparse
// components with off-diagonal entries. The original layout rebuilds
// components 0,4,7 and 1,5,8 from covariances 2,6,9; the reduced layout reads
// trait variances at 10..15; 3,16,17 are decoys. No index is shared between the
// two layouts, so using one for the other lands on a different component.
template <typename Scalar>
Components<Scalar> fixedCorrelationComponents() {
    Components<Scalar> components;
    for (int k = 0; k < 18; k++) {
        const double diagonal = 1.0 + 0.25 * k;
        const double side = 0.125 * (k + 1);
        components.push_back(makeSparse<Scalar>({{diagonal, side, 0.0},
                                                 {side, diagonal + 0.5, 0.25},
                                                 {0.0, 0.25, diagonal + 1.0}}));
    }
    return components;
}

template <typename Scalar>
Vector<Scalar> fixedCorrelationVariance(double offset, double step) {
    Vector<Scalar> variance(18);
    for (int i = 0; i < 18; i++) {
        variance[i] = static_cast<Scalar>(offset + step * i);
    }
    return variance;
}

// Independent dense oracle. A rebuilt component is its original component plus
// the original covariance times half the fixed correlation and the variance
// ratio; every other slot keeps the value already present.
template <typename Scalar>
std::vector<Dense> fixedCorrelationOracle(
    const Vector<Scalar>& previousVariance,
    const BivariateREML::CorrelationLayout& reducedLayout,
    const BivariateREML::CorrelationLayout& originalLayout,
    const std::vector<double>& fixedCorrelationValues,
    const Components<Scalar>& originalComponents) {
    std::vector<Dense> expected;
    for (const Sparse<Scalar>& component : originalComponents) {
        expected.push_back(denseComponent(component));
    }
    for (int i = 0; i < static_cast<int>(fixedCorrelationValues.size()); i++) {
        const int trait1 = originalLayout.trait1[i];
        const int trait2 = originalLayout.trait2[i];
        const int covariance = originalLayout.covariance[i];
        const double g1 =
            static_cast<double>(previousVariance[reducedLayout.trait1[i]]);
        const double g2 =
            static_cast<double>(previousVariance[reducedLayout.trait2[i]]);
        const double trait1Factor =
            0.5 * fixedCorrelationValues[i] * std::sqrt(g2 / g1);
        const double trait2Factor =
            0.5 * fixedCorrelationValues[i] * std::sqrt(g1 / g2);
        expected[trait1] = denseComponent(originalComponents[trait1]) +
                           denseComponent(originalComponents[covariance]) * trait1Factor;
        expected[trait2] = denseComponent(originalComponents[trait2]) +
                           denseComponent(originalComponents[covariance]) * trait2Factor;
    }
    return expected;
}

template <typename Scalar>
bool checkFixedCorrelationComponents(const Components<Scalar>& actual,
                                     const std::vector<Dense>& expected,
                                     const std::vector<int>& written,
                                     double tolerance, const std::string& label) {
    if (!check(actual.size() == expected.size(), "component counts differ")) {
        return false;
    }
    for (int k = 0; k < static_cast<int>(actual.size()); k++) {
        const Dense dense = denseComponent(actual[k]);
        if (dense.rows() != expected[k].rows() ||
            dense.cols() != expected[k].cols()) {
            std::cerr << label << " component " << k << " has the wrong size"
                      << std::endl;
            return false;
        }
        if (std::find(written.begin(), written.end(), k) != written.end()) {
            if (!checkDense(dense, expected[k], tolerance, label.c_str())) {
                return false;
            }
            continue;
        }
        for (int i = 0; i < dense.rows(); i++) {
            for (int j = 0; j < dense.cols(); j++) {
                if (dense(i, j) != expected[k](i, j)) {
                    std::cerr << label << " changed untouched component " << k
                              << " at " << i << "," << j << ": " << dense(i, j)
                              << " != " << expected[k](i, j) << std::endl;
                    return false;
                }
            }
        }
    }
    return true;
}

template <typename Scalar>
bool testUpdateFixedCorrelation(double tolerance) {
    const Components<Scalar> components = fixedCorrelationComponents<Scalar>();
    const Vector<Scalar> variance = fixedCorrelationVariance<Scalar>(0.5, 0.25);
    const BivariateREML::CorrelationLayout originalLayout{
        {0, 4, 7}, {1, 5, 8}, {2, 6, 9}};
    const BivariateREML::CorrelationLayout reducedLayout{
        {10, 11, 12}, {13, 14, 15}, {}};
    const std::vector<double> fixedValues{0.75, -0.5, 0.25};

    Components<Scalar> updated = components;
    updated[16] = makeSparse<Scalar>({{9.5, -1.25, 0.0},
                                      {-1.25, 8.5, 0.75},
                                      {0.0, 0.75, 7.5}});

    std::vector<Dense> expected = fixedCorrelationOracle(
        variance, reducedLayout, originalLayout, fixedValues, components);
    expected[16] = denseComponent(updated[16]);

    BivariateREML::updateFixedCorrelationComponents(
        variance, reducedLayout, originalLayout, fixedValues, components, updated);

    const std::vector<int> written{0, 1, 4, 5, 7, 8};
    return checkFixedCorrelationComponents(
        updated, expected, written, tolerance,
        "fixed-correlation component update differs");
}

// The second call starts from the components already rebuilt by the first call
// with a different variance vector. Rebuilding from the original components
// must reproduce the oracle; accumulating on the earlier result must not.
template <typename Scalar>
bool testUpdateFixedCorrelationRebuild(double tolerance) {
    const Components<Scalar> components = fixedCorrelationComponents<Scalar>();
    const BivariateREML::CorrelationLayout originalLayout{
        {0, 4, 7}, {1, 5, 8}, {2, 6, 9}};
    const BivariateREML::CorrelationLayout reducedLayout{
        {10, 11, 12}, {13, 14, 15}, {}};
    const std::vector<double> fixedValues{0.75, -0.5, 0.25};
    const Vector<Scalar> firstVariance = fixedCorrelationVariance<Scalar>(0.5, 0.25);
    const Vector<Scalar> secondVariance = fixedCorrelationVariance<Scalar>(5.0, -0.2);

    const std::vector<Dense> firstExpected = fixedCorrelationOracle(
        firstVariance, reducedLayout, originalLayout, fixedValues, components);
    const std::vector<Dense> secondExpected = fixedCorrelationOracle(
        secondVariance, reducedLayout, originalLayout, fixedValues, components);

    // The two variance vectors must move the rebuilt components differently,
    // otherwise this fixture cannot see an accumulation.
    bool distinguishes = false;
    for (int k = 0; k < static_cast<int>(components.size()) && !distinguishes; k++) {
        for (int i = 0; i < firstExpected[k].rows() && !distinguishes; i++) {
            for (int j = 0; j < firstExpected[k].cols(); j++) {
                if (firstExpected[k](i, j) != secondExpected[k](i, j)) {
                    distinguishes = true;
                    break;
                }
            }
        }
    }
    if (!check(distinguishes,
               "rebuild fixture does not distinguish the variance vectors")) {
        return false;
    }

    Components<Scalar> updated = components;
    const std::vector<int> written{0, 1, 4, 5, 7, 8};
    BivariateREML::updateFixedCorrelationComponents(
        firstVariance, reducedLayout, originalLayout, fixedValues, components,
        updated);
    if (!checkFixedCorrelationComponents(updated, firstExpected, written, tolerance,
                                         "first fixed-correlation update differs")) {
        return false;
    }

    BivariateREML::updateFixedCorrelationComponents(
        secondVariance, reducedLayout, originalLayout, fixedValues, components,
        updated);
    return checkFixedCorrelationComponents(
        updated, secondExpected, written, tolerance,
        "second fixed-correlation update accumulated the first");
}

// SPD, non-contiguous component indices with unselected decoy components.
template <typename Scalar>
bool testSpdNonContiguous(double tolerance) {
    const int sampleCount = 4;
    const Components<Scalar> components{
        makeSparse<Scalar>({{4.0, 1.0, 0.0, 0.0},
                            {1.0, 2.0, 0.0, 0.0},
                            {0.0, 0.0, 3.0, 0.5},
                            {0.0, 0.0, 0.5, 1.0}}),
        makeSparse<Scalar>({{10.0, 0.0, 0.0, 0.0},
                            {0.0, 20.0, 0.0, 0.0},
                            {0.0, 0.0, 30.0, 0.0},
                            {0.0, 0.0, 0.0, 40.0}}),
        makeSparse<Scalar>({{1.0, 0.25, 0.0, 0.0},
                            {0.25, 1.0, 0.0, 0.0},
                            {0.0, 0.0, 2.0, 0.5},
                            {0.0, 0.0, 0.5, 1.0}}),
        makeSparse<Scalar>({{7.0, 0.0, 0.0, 0.0},
                            {0.0, 7.0, 0.0, 0.0},
                            {0.0, 0.0, 7.0, 0.0},
                            {0.0, 0.0, 0.0, 7.0}})};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.5), static_cast<Scalar>(0.75);
    const std::vector<int> componentIndices{0, 2};

    Matrix<Scalar> inverse = Matrix<Scalar>::Constant(sampleCount, sampleCount,
                                                      static_cast<Scalar>(99.0));
    double logdet = 42.0;
    int method = 0;
    if (!check(BivariateREML::invertV(components, componentIndices, sampleCount,
                                      variance, inverse, logdet, method),
               "non-contiguous SPD inversion failed")) return false;
    if (!check(method == 0, "SPD inversion did not stay on the Cholesky method")) return false;

    const Dense total = formV(components, componentIndices, variance);
    const Dense expected = inverseByCofactors(total);
    const double expectedLogdet = std::log(std::abs(determinant(total)));

    // The two 2x2 diagonal blocks give a literal cross-check of the oracle.
    const double firstDet = 4.33984375;
    const double secondDet = 3.359375;
    Dense blockExpected = Dense::Zero(sampleCount, sampleCount);
    blockExpected(0, 0) = 1.75 / firstDet;
    blockExpected(0, 1) = blockExpected(1, 0) = -0.6875 / firstDet;
    blockExpected(1, 1) = 2.75 / firstDet;
    blockExpected(2, 2) = 1.25 / secondDet;
    blockExpected(2, 3) = blockExpected(3, 2) = -0.625 / secondDet;
    blockExpected(3, 3) = 3.0 / secondDet;

    return checkMatrix(inverse, expected, tolerance,
                       "non-contiguous SPD inverse differs") &&
           checkMatrix(blockExpected, expected, tolerance,
                       "closed-form block inverse differs from the cofactor oracle") &&
           checkClose(logdet, expectedLogdet, tolerance,
                      "non-contiguous SPD logdet differs") &&
           checkClose(logdet, std::log(firstDet * secondDet), tolerance,
                      "non-contiguous SPD logdet differs from the block logdet");
}

// V = [[1,2,0],[2,1,0],[0,0,3]] is indefinite but nonsingular: Cholesky fails
// at the second pivot while LU succeeds.
template <typename Scalar>
bool testCholeskyFallback(double tolerance) {
    const int sampleCount = 3;
    const Components<Scalar> components{
        makeSparse<Scalar>({{1.0, 2.0, 0.0},
                            {2.0, 1.0, 0.0},
                            {0.0, 0.0, 3.0}})};
    Vector<Scalar> variance(1);
    variance << static_cast<Scalar>(1.0);
    const std::vector<int> componentIndices{0};

    Matrix<Scalar> inverse = Matrix<Scalar>::Constant(sampleCount, sampleCount,
                                                      static_cast<Scalar>(-5.0));
    double logdet = -17.0;
    int method = 0;
    if (!check(BivariateREML::invertV(components, componentIndices, sampleCount,
                                      variance, inverse, logdet, method),
               "indefinite inversion failed")) return false;
    if (!check(method == 1, "Cholesky failure did not switch to the LU method")) return false;

    Dense expected = Dense::Zero(sampleCount, sampleCount);
    expected(0, 0) = -1.0 / 3.0;
    expected(0, 1) = expected(1, 0) = 2.0 / 3.0;
    expected(1, 1) = -1.0 / 3.0;
    expected(2, 2) = 1.0 / 3.0;

    return checkMatrix(inverse, expected, tolerance,
                       "indefinite LU inverse differs") &&
           checkClose(logdet, std::log(9.0), tolerance,
                      "indefinite LU log|det| differs");
}

// Starting on method 1 must use LU on the new matrix and replace every piece of
// state left by an earlier Cholesky call.
template <typename Scalar>
bool testLuEntryPoint(double tolerance) {
    const int sampleCount = 4;
    const Components<Scalar> choleskyComponents{
        makeSparse<Scalar>({{3.0, 0.5, 0.0, 0.0},
                            {0.5, 2.0, 0.0, 0.0},
                            {0.0, 0.0, 4.0, 1.0},
                            {0.0, 0.0, 1.0, 3.0}})};
    Vector<Scalar> choleskyVariance(1);
    choleskyVariance << static_cast<Scalar>(1.0);

    Matrix<Scalar> choleskyInverse;
    double choleskyLogdet = 0.0;
    int choleskyMethod = 0;
    if (!check(BivariateREML::invertV(choleskyComponents, {0}, sampleCount,
                                      choleskyVariance, choleskyInverse,
                                      choleskyLogdet, choleskyMethod),
               "preliminary Cholesky inversion failed")) return false;
    if (!check(choleskyMethod == 0, "preliminary inversion did not stay on Cholesky")) return false;

    const Components<Scalar> components{
        makeSparse<Scalar>({{4.0, 1.0, 0.0, 0.0},
                            {1.0, 4.0, 0.0, 0.0},
                            {0.0, 0.0, 2.0, 1.0},
                            {0.0, 0.0, 1.0, 2.0}})};
    Vector<Scalar> variance(1);
    variance << static_cast<Scalar>(1.0);

    Matrix<Scalar> inverse = choleskyInverse;
    double logdet = choleskyLogdet;
    int method = 1;
    if (!check(BivariateREML::invertV(components, {0}, sampleCount, variance,
                                      inverse, logdet, method),
               "LU entry-point inversion failed")) return false;
    if (!check(method == 1, "LU entry point was restored to the Cholesky method")) return false;

    Dense expected = Dense::Zero(sampleCount, sampleCount);
    expected(0, 0) = 4.0 / 15.0;
    expected(0, 1) = expected(1, 0) = -1.0 / 15.0;
    expected(1, 1) = 4.0 / 15.0;
    expected(2, 2) = 2.0 / 3.0;
    expected(2, 3) = expected(3, 2) = -1.0 / 3.0;
    expected(3, 3) = 2.0 / 3.0;

    return checkMatrix(inverse, expected, tolerance,
                       "LU entry-point inverse differs") &&
           checkClose(logdet, std::log(45.0), tolerance,
                      "LU entry-point log|det| differs");
}

// Selected order {1,0} with variances {0.75,0.5}; both components carry
// off-diagonal entries, including entries shared by both components.
template <typename Scalar>
bool testSparseOrderingAndSymmetry(double tolerance) {
    const int sampleCount = 4;
    const Components<Scalar> components{
        makeSparse<Scalar>({{2.0, 0.25, 0.0, 0.75},
                            {0.25, 1.5, 0.0, 0.0},
                            {0.0, 0.0, 2.0, 0.25},
                            {0.75, 0.0, 0.25, 2.0}}),
        makeSparse<Scalar>({{2.0, 0.0, 0.0, 0.5},
                            {0.0, 3.0, 0.5, 0.0},
                            {0.0, 0.5, 2.5, 0.0},
                            {0.5, 0.0, 0.0, 1.5}})};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.75), static_cast<Scalar>(0.5);
    const std::vector<int> componentIndices{1, 0};

    Matrix<Scalar> inverse;
    double logdet = 0.0;
    int method = 0;
    if (!check(BivariateREML::invertV(components, componentIndices, sampleCount,
                                      variance, inverse, logdet, method),
               "ordered sparse inversion failed")) return false;
    if (!check(method == 0, "ordered sparse inversion left the Cholesky method")) return false;

    const Dense total = formV(components, componentIndices, variance);
    const Dense expected = inverseByCofactors(total);
    const double expectedLogdet = std::log(std::abs(determinant(total)));

    // formV walks componentIndices in order; recompute with the component
    // vector order reversed into {component1, component0} and confirm the same
    // dense V, so the selected order and variances are paired correctly.
    const Components<Scalar> reversedComponents{components[1], components[0]};
    Vector<Scalar> reversedVariance(2);
    reversedVariance << static_cast<Scalar>(0.75), static_cast<Scalar>(0.5);
    const Dense reversed = formV(reversedComponents, {0, 1}, reversedVariance);
    if (!checkDense(reversed, total, tolerance,
                    "reversed component order changed the dense V")) return false;

    for (int i = 0; i < sampleCount; i++) {
        for (int j = 0; j < sampleCount; j++) {
            if (inverse(i, j) != inverse(j, i)) {
                std::cerr << "symmetric writeback differs at " << i << "," << j << std::endl;
                return false;
            }
        }
    }

    return checkMatrix(inverse, expected, tolerance,
                       "ordered sparse inverse differs") &&
           checkClose(logdet, expectedLogdet, tolerance,
                      "ordered sparse logdet differs");
}

// A deliberately asymmetric 6x6 matrix with one zero entry.
template <typename Scalar>
Matrix<Scalar> bivariateGrmFixture() {
    Matrix<Scalar> grm(6, 6);
    for (int rowIndex = 0; rowIndex < 6; rowIndex++) {
        for (int colIndex = 0; colIndex < 6; colIndex++) {
            grm(rowIndex, colIndex) = static_cast<Scalar>(100.0 * rowIndex + colIndex + 0.25);
        }
    }
    grm(4, 1) = static_cast<Scalar>(0.0);
    return grm;
}

template <typename Scalar>
Components<Scalar> emptyComponents(int count, int size) {
    Components<Scalar> components;
    const std::vector<int> capacity(size, size);
    for (int i = 0; i < count; i++) {
        components.push_back(Sparse<Scalar>(size, size));
    }
    // Moves during vector growth drop the uncompressed reservation, so reserve
    // only after every component exists.
    for (int i = 0; i < count; i++) {
        components[i].reserve(capacity);
    }
    return components;
}

template <typename Scalar>
int storedEntryCount(const Sparse<Scalar>& component) {
    int count = 0;
    for (int k = 0; k < component.outerSize(); k++) {
        for (typename Sparse<Scalar>::InnerIterator it(component, k); it; ++it) {
            count++;
        }
    }
    return count;
}

struct GeneticBlocks {
    Dense trait1;
    Dense trait2;
    Dense covariance;
};

GeneticBlocks keepMapGeneticBlocks() {
    GeneticBlocks blocks;
    blocks.trait1 = (Dense(5, 5) << 101.25, 102.25, 105.25, 0.0, 0.0,
                     201.25, 202.25, 205.25, 0.0, 0.0,
                     501.25, 502.25, 505.25, 0.0, 0.0,
                     0.0, 0.0, 0.0, 0.0, 0.0,
                     0.0, 0.0, 0.0, 0.0, 0.0)
                        .finished();
    blocks.trait2 = (Dense(5, 5) << 0.0, 0.0, 0.0, 0.0, 0.0,
                     0.0, 0.0, 0.0, 0.0, 0.0,
                     0.0, 0.0, 0.0, 0.0, 0.0,
                     0.0, 0.0, 0.0, 404.25, 405.25,
                     0.0, 0.0, 0.0, 504.25, 505.25)
                        .finished();
    blocks.covariance = (Dense(5, 5) << 0.0, 0.0, 0.0, 104.25, 105.25,
                         0.0, 0.0, 0.0, 204.25, 205.25,
                         0.0, 0.0, 0.0, 504.25, 505.25,
                         0.0, 402.25, 405.25, 0.0, 0.0,
                         501.25, 502.25, 505.25, 0.0, 0.0)
                            .finished();
    return blocks;
}

struct ResidualBlocks {
    Dense trait1;
    Dense trait2;
    Dense covariance;
};

ResidualBlocks residualBlocks() {
    ResidualBlocks blocks;
    blocks.trait1 = (Dense(5, 5) << 1.0, 0.0, 0.0, 0.0, 0.0,
                     0.0, 1.0, 0.0, 0.0, 0.0,
                     0.0, 0.0, 1.0, 0.0, 0.0,
                     0.0, 0.0, 0.0, 0.0, 0.0,
                     0.0, 0.0, 0.0, 0.0, 0.0)
                        .finished();
    blocks.trait2 = (Dense(5, 5) << 0.0, 0.0, 0.0, 0.0, 0.0,
                     0.0, 0.0, 0.0, 0.0, 0.0,
                     0.0, 0.0, 0.0, 0.0, 0.0,
                     0.0, 0.0, 0.0, 1.0, 0.0,
                     0.0, 0.0, 0.0, 0.0, 1.0)
                        .finished();
    blocks.covariance = (Dense(5, 5) << 0.0, 0.0, 0.0, 0.0, 0.0,
                         0.0, 0.0, 0.0, 0.0, 0.0,
                         0.0, 0.0, 0.0, 0.0, 1.0,
                         0.0, 0.0, 0.0, 0.0, 0.0,
                         0.0, 0.0, 1.0, 0.0, 0.0)
                            .finished();
    return blocks;
}

// Literal component plans for G = 1, 2 with and without the residual
// covariance, all at the asymmetric sizes n1 = 3 and n2 = 2.
struct PlanOracle {
    int geneticComponentCount;
    bool ignoreCe;
    int componentCount;
    std::vector<int> componentIndices;
    BivariateREML::CorrelationLayout correlation;
    std::vector<BivariateREML::ReserveCapacity> reserve;
};

std::vector<PlanOracle> componentPlanOracles() {
    return {
        {1, false, 6, {0, 1, 2, 3, 4, 5}, {{0, 3}, {1, 4}, {2, 5}}, {{3, 0}, {0, 2}, {2, 3}, {1, 0}, {0, 1}, {2, 3}}},
        {1, true, 5, {0, 1, 2, 3, 4}, {{0, 3}, {1, 4}, {2}}, {{3, 0}, {0, 2}, {2, 3}, {1, 0}, {0, 1}}},
        {2, false, 9, {0, 1, 2, 3, 4, 5, 6, 7, 8}, {{0, 3, 6}, {1, 4, 7}, {2, 5, 8}}, {{3, 0}, {0, 2}, {2, 3}, {3, 0}, {0, 2}, {2, 3}, {1, 0}, {0, 1}, {2, 3}}},
        {2, true, 8, {0, 1, 2, 3, 4, 5, 6, 7}, {{0, 3, 6}, {1, 4, 7}, {2, 5}}, {{3, 0}, {0, 2}, {2, 3}, {3, 0}, {0, 2}, {2, 3}, {1, 0}, {0, 1}}},
    };
}

bool checkComponentPlan(const BivariateREML::ComponentPlan& plan,
                        const PlanOracle& oracle) {
    const std::string label =
        "plan G=" + std::to_string(oracle.geneticComponentCount) +
        (oracle.ignoreCe ? " ignoreCe" : " keepCe");
    if (!check(plan.n1 == 3 && plan.n2 == 2,
               (label + " sample sizes differ").c_str())) return false;
    if (!check(static_cast<int>(plan.componentIndices.size()) ==
                   oracle.componentCount,
               (label + " component count differs").c_str())) return false;
    for (int i = 0; i < oracle.componentCount; i++) {
        if (!check(plan.componentIndices[i] == i,
                   (label + " component index " + std::to_string(i) +
                    " differs")
                       .c_str())) return false;
    }
    if (!check(plan.componentIndices == oracle.componentIndices,
               (label + " component indices differ").c_str())) return false;
    if (!check(plan.correlation.trait1 == oracle.correlation.trait1,
               (label + " trait 1 positions differ").c_str())) return false;
    if (!check(plan.correlation.trait2 == oracle.correlation.trait2,
               (label + " trait 2 positions differ").c_str())) return false;
    if (!check(plan.correlation.covariance == oracle.correlation.covariance,
               (label + " covariance positions differ").c_str())) return false;
    if (!check(static_cast<int>(plan.reserve.size()) == oracle.componentCount,
               (label + " reserve pair count differs").c_str())) return false;
    for (int i = 0; i < oracle.componentCount; i++) {
        if (!check(plan.reserve[i] == oracle.reserve[i],
                   (label + " reserve pair " + std::to_string(i) +
                    " differs")
                       .c_str())) return false;
    }
    return true;
}

bool testComponentPlans() {
    for (const PlanOracle& oracle : componentPlanOracles()) {
        const BivariateREML::ComponentPlan plan =
            BivariateREML::makeComponentPlan(
                oracle.geneticComponentCount, 3, 2, oracle.ignoreCe);
        if (!checkComponentPlan(plan, oracle)) return false;
    }
    return true;
}

template <typename Scalar>
bool testComponentPlanApplication(double tolerance) {
    const Matrix<Scalar> grm = bivariateGrmFixture<Scalar>();
    const std::vector<int> keep{1, 4, 2, 5};
    const std::vector<int> nms1{0, 2, 3};
    const std::vector<int> nms2{1, 3};
    const int n1 = 3;
    const int n2 = 2;
    const GeneticBlocks genetic = keepMapGeneticBlocks();
    const ResidualBlocks residual = residualBlocks();

    for (const PlanOracle& oracle : componentPlanOracles()) {
        const BivariateREML::ComponentPlan plan =
            BivariateREML::makeComponentPlan(
                oracle.geneticComponentCount, n1, n2, oracle.ignoreCe);
        const std::string label =
            "plan application G=" + std::to_string(oracle.geneticComponentCount) +
            (oracle.ignoreCe ? " ignoreCe" : " keepCe");

        Components<Scalar> components;
        BivariateREML::reserveComponents(components, plan);
        if (!check(static_cast<int>(components.size()) == oracle.componentCount,
                   (label + " component count differs").c_str())) return false;
        for (int i = 0; i < oracle.componentCount; i++) {
            if (!check(components[i].rows() == n1 + n2 &&
                           components[i].cols() == n1 + n2,
                       (label + " component size differs").c_str())) return false;
        }

        for (int k = 0; k < oracle.geneticComponentCount; k++) {
            const int pos = plan.correlation.trait1[k];
            BivariateREML::fillGeneticComponents(
                grm, keep, keep, nms1, nms2, n1, n2, components, pos);
            if (!checkDense(denseComponent(components[pos]), genetic.trait1,
                            tolerance, (label + " genetic trait 1 differs").c_str()) ||
                !checkDense(denseComponent(components[pos + 1]), genetic.trait2,
                            tolerance, (label + " genetic trait 2 differs").c_str()) ||
                !checkDense(denseComponent(components[pos + 2]),
                            genetic.covariance, tolerance,
                            (label + " genetic covariance differs").c_str())) {
                return false;
            }
            if (!check(storedEntryCount(components[pos]) == 9,
                       (label + " genetic trait 1 entry count differs").c_str()) ||
                !check(storedEntryCount(components[pos + 1]) == 4,
                       (label + " genetic trait 2 entry count differs").c_str()) ||
                !check(storedEntryCount(components[pos + 2]) == 12,
                       (label + " genetic covariance entry count differs").c_str())) {
                return false;
            }
        }

        const int residualPos = plan.correlation.trait1.back();
        BivariateREML::fillResidualComponents(
            nms1, nms2, n1, n2, oracle.ignoreCe, components, residualPos);
        if (!checkDense(denseComponent(components[residualPos]), residual.trait1,
                        tolerance, (label + " residual trait 1 differs").c_str()) ||
            !checkDense(denseComponent(components[residualPos + 1]), residual.trait2,
                        tolerance, (label + " residual trait 2 differs").c_str())) {
            return false;
        }
        if (!check(storedEntryCount(components[residualPos]) == 3,
                   (label + " residual trait 1 entry count differs").c_str()) ||
            !check(storedEntryCount(components[residualPos + 1]) == 2,
                   (label + " residual trait 2 entry count differs").c_str())) {
            return false;
        }
        if (!oracle.ignoreCe) {
            if (!checkDense(denseComponent(components[residualPos + 2]),
                            residual.covariance, tolerance,
                            (label + " residual covariance differs").c_str())) {
                return false;
            }
            if (!check(storedEntryCount(components[residualPos + 2]) == 2,
                       (label + " residual covariance entry count differs").c_str())) {
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool testGeneticComponentsKeepMap(double tolerance) {
    const Matrix<Scalar> grm = bivariateGrmFixture<Scalar>();
    const std::vector<int> keep{1, 4, 2, 5};
    const std::vector<int> nms1{0, 2, 3};
    const std::vector<int> nms2{1, 3};
    const int n1 = 3;
    const int n2 = 2;
    Components<Scalar> components = emptyComponents<Scalar>(9, n1 + n2);

    BivariateREML::fillGeneticComponents(
        grm, keep, keep, nms1, nms2, n1, n2, components, 0);

    const GeneticBlocks expected = keepMapGeneticBlocks();

    if (!checkDense(denseComponent(components[0]), expected.trait1, tolerance,
                    "keep-map G1 differs")) return false;
    if (!checkDense(denseComponent(components[1]), expected.trait2, tolerance,
                    "keep-map G2 differs")) return false;
    if (!checkDense(denseComponent(components[2]), expected.covariance, tolerance,
                    "keep-map GC differs")) return false;

    return check(storedEntryCount(components[0]) == 9,
                 "keep-map G1 stored entry count differs") &&
           check(storedEntryCount(components[1]) == 4,
                 "keep-map G2 stored entry count differs") &&
           check(storedEntryCount(components[2]) == 12,
                 "keep-map GC stored entry count differs");
}

template <typename Scalar>
bool testGeneticComponentsMixedMaps(double tolerance) {
    const Matrix<Scalar> grm = bivariateGrmFixture<Scalar>();
    const std::vector<int> keep{1, 4, 2, 5};
    const std::vector<int> kp{4, 0, 3, 1};
    const std::vector<int> nms1{0, 2, 3};
    const std::vector<int> nms2{1, 3};
    const int n1 = 3;
    const int n2 = 2;
    Components<Scalar> components = emptyComponents<Scalar>(9, n1 + n2);

    BivariateREML::fillGeneticComponents(
        grm, kp, keep, nms1, nms2, n1, n2, components, 0);

    const Dense expectedG1 = (Dense(5, 5) << 0.0, 402.25, 405.25, 0.0, 0.0,
                              301.25, 302.25, 305.25, 0.0, 0.0,
                              101.25, 102.25, 105.25, 0.0, 0.0,
                              0.0, 0.0, 0.0, 0.0, 0.0,
                              0.0, 0.0, 0.0, 0.0, 0.0)
                                 .finished();
    const Dense expectedG2 = (Dense(5, 5) << 0.0, 0.0, 0.0, 0.0, 0.0,
                              0.0, 0.0, 0.0, 0.0, 0.0,
                              0.0, 0.0, 0.0, 0.0, 0.0,
                              0.0, 0.0, 0.0, 4.25, 5.25,
                              0.0, 0.0, 0.0, 104.25, 105.25)
                                 .finished();
    const Dense expectedGc = (Dense(5, 5) << 0.0, 0.0, 0.0, 404.25, 405.25,
                              0.0, 0.0, 0.0, 304.25, 305.25,
                              0.0, 0.0, 0.0, 104.25, 105.25,
                              1.25, 2.25, 5.25, 0.0, 0.0,
                              101.25, 102.25, 105.25, 0.0, 0.0)
                                 .finished();

    // The same fixture selected with kp x kp or keep x keep gives different
    // G1 values, so the mixed map must be used.
    const Dense keepG1 = (Dense(3, 3) << 101.25, 102.25, 105.25,
                          201.25, 202.25, 205.25,
                          501.25, 502.25, 505.25)
                             .finished();
    const Dense kpG1 = (Dense(3, 3) << 404.25, 403.25, 0.0,
                        304.25, 303.25, 301.25,
                        104.25, 103.25, 101.25)
                           .finished();
    if (!check(expectedG1(0, 0) != keepG1(0, 0) &&
                   expectedG1(0, 0) != kpG1(0, 0),
               "mixed-map fixture does not distinguish the map layouts")) {
        return false;
    }

    if (!checkDense(denseComponent(components[0]), expectedG1, tolerance,
                    "mixed-map G1 differs")) return false;
    if (!checkDense(denseComponent(components[1]), expectedG2, tolerance,
                    "mixed-map G2 differs")) return false;
    if (!checkDense(denseComponent(components[2]), expectedGc, tolerance,
                    "mixed-map GC differs")) return false;

    const Dense actualGc = denseComponent(components[2]);
    if (!checkClose(actualGc(0, 4), 405.25, tolerance,
                    "mixed-map GC upper sentinel differs") ||
        !checkClose(actualGc(4, 0), 101.25, tolerance,
                    "mixed-map GC lower sentinel differs")) {
        return false;
    }
    if (!check(storedEntryCount(components[0]) == 9,
               "mixed-map G1 stored entry count differs") ||
        !check(storedEntryCount(components[1]) == 4,
               "mixed-map G2 stored entry count differs") ||
        !check(storedEntryCount(components[2]) == 12,
               "mixed-map GC stored entry count differs")) {
        return false;
    }

    // A second GRM at pos 3 must land in blocks 3, 4 and 5 and nowhere else.
    BivariateREML::fillGeneticComponents(
        grm, kp, keep, nms1, nms2, n1, n2, components, 3);
    if (!checkDense(denseComponent(components[3]), expectedG1, tolerance,
                    "second-GRM G1 placement differs") ||
        !checkDense(denseComponent(components[4]), expectedG2, tolerance,
                    "second-GRM G2 placement differs") ||
        !checkDense(denseComponent(components[5]), expectedGc, tolerance,
                    "second-GRM GC placement differs")) {
        return false;
    }
    for (int pos = 6; pos < 9; pos++) {
        if (!checkDense(denseComponent(components[pos]), Dense::Zero(n1 + n2, n1 + n2),
                        tolerance, "genetic fill wrote a residual component")) {
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool testResidualComponents(double tolerance) {
    const std::vector<int> nms1{0, 2, 3};
    const std::vector<int> nms2{1, 3};
    const int n1 = 3;
    const int n2 = 2;
    Components<Scalar> components = emptyComponents<Scalar>(9, n1 + n2);

    BivariateREML::fillResidualComponents(
        nms1, nms2, n1, n2, false, components, 6);

    const ResidualBlocks expected = residualBlocks();

    if (!checkDense(denseComponent(components[6]), expected.trait1, tolerance,
                    "residual E1 differs") ||
        !checkDense(denseComponent(components[7]), expected.trait2, tolerance,
                    "residual E2 differs") ||
        !checkDense(denseComponent(components[8]), expected.covariance, tolerance,
                    "residual EC differs")) {
        return false;
    }
    const Dense actualEc = denseComponent(components[8]);
    if (!checkClose(actualEc(4, 2), 1.0, tolerance,
                    "residual EC lower overlap differs") ||
        !checkClose(actualEc(2, 4), 1.0, tolerance,
                    "residual EC upper overlap differs")) {
        return false;
    }
    if (!check(storedEntryCount(components[6]) == 3,
               "residual E1 stored entry count differs") ||
        !check(storedEntryCount(components[7]) == 2,
               "residual E2 stored entry count differs") ||
        !check(storedEntryCount(components[8]) == 2,
               "residual EC stored entry count differs")) {
        return false;
    }

    // ignoreCe must leave a pre-existing component at pos+2 untouched.
    Components<Scalar> ignored = emptyComponents<Scalar>(9, n1 + n2);
    ignored[8].insertBackUncompressed(0, 1) = static_cast<Scalar>(7.5);
    ignored[8].finalize();
    BivariateREML::fillResidualComponents(
        nms1, nms2, n1, n2, true, ignored, 6);
    if (!checkDense(denseComponent(ignored[6]), expected.trait1, tolerance,
                    "ignored-residual E1 differs") ||
        !checkDense(denseComponent(ignored[7]), expected.trait2, tolerance,
                    "ignored-residual E2 differs")) {
        return false;
    }
    const Dense sentinel = denseComponent(ignored[8]);
    Dense expectedSentinel = Dense::Zero(n1 + n2, n1 + n2);
    expectedSentinel(0, 1) = 7.5;
    return checkDense(sentinel, expectedSentinel, tolerance,
                      "ignoreCe touched the residual covariance component") &&
           check(storedEntryCount(ignored[8]) == 1,
                 "ignoreCe created entries in the residual covariance component");
}

// The 4x3 design is asymmetric and every stacked row copies one design row
// into one half of the output, so a transposed, interleaved or zero-filled
// layout lands on a different value.
template <typename Scalar>
bool testStackDesign() {
    Matrix<Scalar> design(4, 3);
    design << 1, 2, 3,
        4, 5, 6,
        7, 8, 9,
        10, 11, 12;
    const std::vector<int> nms1{0, 2, 3};
    const std::vector<int> nms2{1, 3};
    const int n1 = 3;
    const int n2 = 2;

    const Dense expected = (Dense(5, 6) << 1.0, 2.0, 3.0, 0.0, 0.0, 0.0,
                            7.0, 8.0, 9.0, 0.0, 0.0, 0.0,
                            10.0, 11.0, 12.0, 0.0, 0.0, 0.0,
                            0.0, 0.0, 0.0, 4.0, 5.0, 6.0,
                            0.0, 0.0, 0.0, 10.0, 11.0, 12.0)
                               .finished();
    const Dense expectedDesign = (Dense(4, 3) << 1.0, 2.0, 3.0,
                                  4.0, 5.0, 6.0,
                                  7.0, 8.0, 9.0,
                                  10.0, 11.0, 12.0)
                                     .finished();

    const Matrix<Scalar> stacked =
        BivariateREML::stackDesign(design, nms1, nms2, n1, n2);

    return checkMatrix(stacked, expected, 0.0, "stacked design differs") &&
           checkMatrix(design, expectedDesign, 0.0,
                       "stacked design mutated its input");
}

template <typename Scalar>
bool testGeneticComponentLayouts(double tolerance) {
    return testGeneticComponentsKeepMap<Scalar>(tolerance) &&
           testGeneticComponentsMixedMaps<Scalar>(tolerance);
}

struct Symmetric2Eigen {
    double small;
    double large;
    Dense smallVector;
    Dense largeVector;
};

// Explicit 2x2 self-adjoint eigendecomposition, without Eigen's solver.
Symmetric2Eigen decompose2(double variance1, double variance2, double covariance) {
    const double midpoint = 0.5 * (variance1 + variance2);
    const double radius = std::sqrt(0.25 * (variance1 - variance2) * (variance1 - variance2) + covariance * covariance);
    Symmetric2Eigen result;
    result.small = midpoint - radius;
    result.large = midpoint + radius;

    Dense smallVector(2, 1);
    if (covariance != 0.0) {
        smallVector(0, 0) = covariance;
        smallVector(1, 0) = result.small - variance1;
    } else if (variance1 <= variance2) {
        smallVector(0, 0) = 1.0;
        smallVector(1, 0) = 0.0;
    } else {
        smallVector(0, 0) = 0.0;
        smallVector(1, 0) = 1.0;
    }
    smallVector /= std::sqrt(smallVector(0, 0) * smallVector(0, 0) +
                             smallVector(1, 0) * smallVector(1, 0));
    result.smallVector = smallVector;

    Dense largeVector(2, 1);
    largeVector(0, 0) = -smallVector(1, 0);
    largeVector(1, 0) = smallVector(0, 0);
    result.largeVector = largeVector;
    return result;
}

Dense reconstruct2(double small, double large, const Symmetric2Eigen& eigen) {
    return small * eigen.smallVector * eigen.smallVector.transpose() +
           large * eigen.largeVector * eigen.largeVector.transpose();
}

// Literal legacy bending formula for the two ordered eigenvalues.
void bend2(double& small, double& large, double diagonalScale) {
    const double originalMean = 0.5 * (small + large);
    double sum = 0.0;
    double lastNegative = 0.0;
    const double values[2] = {small, large};
    for (double value : values) {
        if (value < 0.0) {
            sum += value;
            lastNegative = -value;
        }
    }
    const double weight = sum * sum / diagonalScale + 1.0;
    if (small < 0.0) small = lastNegative * (sum - small) * (sum - small) / weight;
    if (large < 0.0) large = lastNegative * (sum - large) * (sum - large) / weight;
    const double newMean = 0.5 * (small + large);
    small *= originalMean / newMean;
    large *= originalMean / newMean;
}

Dense constrainedExpected(const Dense& matrix, double diagonalScale) {
    const Symmetric2Eigen eigen = decompose2(matrix(0, 0), matrix(1, 1), matrix(0, 1));
    if (std::min(eigen.small, eigen.large) > 0.0) return matrix;
    double small = eigen.small;
    double large = eigen.large;
    bend2(small, large, diagonalScale);
    return reconstruct2(small, large, eigen);
}

std::vector<double> constrainOracle(std::vector<double> values,
                                    const BivariateREML::CorrelationLayout& layout,
                                    bool ignoreResidualCovariance,
                                    double diagonalScale, bool backward) {
    const auto covarianceCount = static_cast<int>(layout.covariance.size());
    int varianceOffset = static_cast<int>(layout.trait1.size()) - covarianceCount;
    if (ignoreResidualCovariance) varianceOffset--;
    for (int step = 0; step < covarianceCount; step++) {
        const int cPos = backward ? covarianceCount - 1 - step : step;
        const int vPos = cPos + varianceOffset;
        Dense matrix(2, 2);
        matrix(0, 0) = values[layout.trait1[vPos]];
        matrix(1, 1) = values[layout.trait2[vPos]];
        matrix(0, 1) = matrix(1, 0) = values[layout.covariance[cPos]];
        const Dense expected = constrainedExpected(matrix, diagonalScale);
        values[layout.trait1[vPos]] = expected(0, 0);
        values[layout.trait2[vPos]] = expected(1, 1);
        values[layout.covariance[cPos]] = expected(0, 1);
    }
    return values;
}

// Explicit J^T H J for correlation = covarianceValue / sqrt(V1 V2), with
// J_V1 = -correlation / (2 V1), J_V2 = -correlation / (2 V2), J_covarianceValue = 1 / sqrt(V1 V2).
double correlationVarianceOracle(const Dense& varcmp, const Dense& information,
                                 const BivariateREML::CorrelationLayout& layout,
                                 int component) {
    const int i1 = layout.trait1[component];
    const int i2 = layout.trait2[component];
    const int ic = layout.covariance[component];
    const double V1 = varcmp(i1, 0);
    const double V2 = varcmp(i2, 0);
    const double covarianceValue = varcmp(ic, 0);
    const double correlation = covarianceValue / std::sqrt(V1 * V2);
    const double jV1 = -correlation / (2 * V1);
    const double jV2 = -correlation / (2 * V2);
    const double jC = 1.0 / std::sqrt(V1 * V2);
    return jV1 * jV1 * information(i1, i1) +
           jV2 * jV2 * information(i2, i2) +
           jC * jC * information(ic, ic) +
           2.0 * (jV1 * jV2 * information(i1, i2) +
                  jV1 * jC * information(i1, ic) +
                  jV2 * jC * information(i2, ic));
}

Dense correlationInformation(int size) {
    Dense block(3, 3);
    block << 0.010225, 0.001345, -0.000712,
        0.001345, 0.013520, 0.001153,
        -0.000712, 0.001153, 0.015840;
    Dense information = Dense::Zero(size, size);
    for (int blockIndex = 0; blockIndex < size / 3; blockIndex++) {
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                information(3 * blockIndex + i, 3 * blockIndex + j) =
                    (blockIndex == 0 ? 1.0 : 1.6) * block(i, j);
            }
        }
    }
    return information;
}

template <typename Scalar>
bool testConstrainSingle(double tolerance) {
    const BivariateREML::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    const double diagonalScale = 0.01;
    const std::vector<double> input{1.1, 0.7, 1.05, 0.5, 0.6, 0.1};
    const std::vector<double> expected =
        constrainOracle(input, layout, false, diagonalScale, true);
    Vector<Scalar> varcmp(static_cast<int>(input.size()));
    for (int i = 0; i < static_cast<int>(input.size()); i++) {
        varcmp[i] = static_cast<Scalar>(input[i]);
    }

    BivariateREML::constrainCorrelation(varcmp, layout, false, diagonalScale);

    if (!check(std::abs(expected[0] - input[0]) > 1e-6,
               "single non-PD constrain fixture did not bend")) return false;
    if (!checkClose(static_cast<double>(varcmp[3]), input[3], tolerance,
                    "positive-definite residual trait 1 variance was modified")) {
        return false;
    }
    if (!checkClose(static_cast<double>(varcmp[4]), input[4], tolerance,
                    "positive-definite residual trait 2 variance was modified")) {
        return false;
    }
    for (int i = 0; i < static_cast<int>(input.size()); i++) {
        if (!checkClose(static_cast<double>(varcmp[i]), expected[i], tolerance,
                        "single constrained component differs")) return false;
    }
    return true;
}

template <typename Scalar>
bool testConstrainPositiveDefinite(double tolerance) {
    const BivariateREML::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    Vector<Scalar> varcmp(6);
    varcmp << static_cast<Scalar>(0.9), static_cast<Scalar>(1.4),
        static_cast<Scalar>(0.35), static_cast<Scalar>(0.7),
        static_cast<Scalar>(0.8), static_cast<Scalar>(0.2);

    BivariateREML::constrainCorrelation(varcmp, layout, false, 0.01);

    return check(varcmp[0] == static_cast<Scalar>(0.9),
                 "positive-definite trait 1 variance was modified") &&
           check(varcmp[1] == static_cast<Scalar>(1.4),
                 "positive-definite trait 2 variance was modified") &&
           check(varcmp[2] == static_cast<Scalar>(0.35),
                 "positive-definite covariance was modified") &&
           checkClose(static_cast<double>(varcmp[0]), 0.9, tolerance,
                      "positive-definite trait 1 variance changed") &&
           checkClose(static_cast<double>(varcmp[1]), 1.4, tolerance,
                      "positive-definite trait 2 variance changed") &&
           checkClose(static_cast<double>(varcmp[2]), 0.35, tolerance,
                      "positive-definite covariance changed") &&
           checkClose(static_cast<double>(varcmp[3]), 0.7, tolerance,
                      "positive-definite residual trait 1 variance changed") &&
           checkClose(static_cast<double>(varcmp[4]), 0.8, tolerance,
                      "positive-definite residual trait 2 variance changed") &&
           checkClose(static_cast<double>(varcmp[5]), 0.2, tolerance,
                      "positive-definite residual covariance changed");
}

// Ignoring the residual covariance removes the final covariance position, so
// the last genetic block pairs with trait positions 3 and 4.
template <typename Scalar>
bool testConstrainIgnoreResidual(double tolerance) {
    const BivariateREML::CorrelationLayout layout{
        {0, 3, 6}, {1, 4, 7}, {2, 5}};
    const double diagonalScale = 0.01;
    const std::vector<double> input{
        0.9, 0.8, 0.95, 1.3, 0.6, 0.75, 0.5, 0.4};
    const std::vector<double> expected =
        constrainOracle(input, layout, true, diagonalScale, true);
    Vector<Scalar> varcmp(static_cast<int>(input.size()));
    for (int i = 0; i < static_cast<int>(input.size()); i++) {
        varcmp[i] = static_cast<Scalar>(input[i]);
    }

    BivariateREML::constrainCorrelation(varcmp, layout, true, diagonalScale);

    if (!check(std::abs(expected[0] - input[0]) > 1e-6,
               "ignored-residual fixture did not bend the first component")) {
        return false;
    }
    if (!checkClose(static_cast<double>(varcmp[3]), input[3], tolerance,
                    "ignored-residual fixture changed the second trait 1 variance")) {
        return false;
    }
    if (!checkClose(static_cast<double>(varcmp[4]), input[4], tolerance,
                    "ignored-residual fixture changed the second trait 2 variance")) {
        return false;
    }
    if (!checkClose(static_cast<double>(varcmp[5]), input[5], tolerance,
                    "ignored-residual fixture changed the second covariance")) {
        return false;
    }
    for (int i = 0; i < static_cast<int>(input.size()); i++) {
        if (!checkClose(static_cast<double>(varcmp[i]), expected[i], tolerance,
                        "ignored-residual constrained component differs")) {
            return false;
        }
    }
    return true;
}

// Repeated positions make the iteration order visible: the backward oracle
// writes position 0 before the earlier covariance block reads it.
template <typename Scalar>
bool testConstrainBackwardOrder(double tolerance) {
    const BivariateREML::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 0}};
    const double diagonalScale = 0.01;
    const std::vector<double> input{0.6, 0.8, 1.0, 0.3, 0.5};
    const std::vector<double> expected =
        constrainOracle(input, layout, false, diagonalScale, true);
    const std::vector<double> forward =
        constrainOracle(input, layout, false, diagonalScale, false);
    bool orderMatters = false;
    for (int i = 0; i < static_cast<int>(input.size()); i++) {
        if (std::abs(expected[i] - forward[i]) > 1e-9) orderMatters = true;
    }
    if (!check(orderMatters, "backward-order fixture does not distinguish order")) {
        return false;
    }

    Vector<Scalar> varcmp(static_cast<int>(input.size()));
    for (int i = 0; i < static_cast<int>(input.size()); i++) {
        varcmp[i] = static_cast<Scalar>(input[i]);
    }
    BivariateREML::constrainCorrelation(varcmp, layout, false, diagonalScale);

    for (int i = 0; i < static_cast<int>(input.size()); i++) {
        if (!checkClose(static_cast<double>(varcmp[i]), expected[i], tolerance,
                        "backward-order constrained component differs")) {
            return false;
        }
    }
    return true;
}

template <typename Scalar>
Dense scalarToDense(const Vector<Scalar>& source) {
    Dense result(source.size(), 1);
    for (int i = 0; i < source.size(); i++) {
        result(i, 0) = static_cast<double>(source[i]);
    }
    return result;
}

template <typename Scalar>
Dense scalarToDense(const Matrix<Scalar>& source) {
    Dense result(source.rows(), source.cols());
    for (int i = 0; i < source.rows(); i++) {
        for (int j = 0; j < source.cols(); j++) {
            result(i, j) = static_cast<double>(source(i, j));
        }
    }
    return result;
}

template <typename Scalar>
Matrix<Scalar> denseToScalar(const Dense& source) {
    Matrix<Scalar> result(source.rows(), source.cols());
    for (int i = 0; i < source.rows(); i++) {
        for (int j = 0; j < source.cols(); j++) {
            result(i, j) = static_cast<Scalar>(source(i, j));
        }
    }
    return result;
}

template <typename Scalar>
bool testCalculateSingle(double tolerance) {
    const BivariateREML::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    Vector<Scalar> varcmp(6);
    varcmp << static_cast<Scalar>(0.8), static_cast<Scalar>(1.1),
        static_cast<Scalar>(0.55), static_cast<Scalar>(0.6),
        static_cast<Scalar>(0.7), static_cast<Scalar>(0.1);
    const Dense informationDense = correlationInformation(6);

    Vector<Scalar> rg;
    Vector<Scalar> rgVariance;
    std::vector<std::string> names;
    BivariateREML::calculateCorrelation(varcmp, denseToScalar<Scalar>(informationDense),
                                        layout, rg, rgVariance, names);

    const Dense varcmpDense = scalarToDense(varcmp);
    const double expectedRg = varcmpDense(2, 0) /
                              std::sqrt(varcmpDense(0, 0) * varcmpDense(1, 0));
    const double expectedVariance =
        correlationVarianceOracle(varcmpDense, informationDense, layout, 0);

    return check(rg.size() == 1, "single correlation vector has the wrong size") &&
           check(rgVariance.size() == 1,
                 "single correlation variance vector has the wrong size") &&
           check(names.size() == 1 && names[0] == "rG",
                 "single correlation name differs") &&
           checkClose(static_cast<double>(rg[0]), expectedRg, tolerance,
                      "single genetic correlation differs") &&
           checkClose(static_cast<double>(rgVariance[0]), expectedVariance, tolerance,
                      "single genetic correlation variance differs");
}

template <typename Scalar>
bool testCalculateMultiple(double tolerance) {
    const BivariateREML::CorrelationLayout layout{
        {0, 3, 6}, {1, 4, 7}, {2, 5, 8}};
    Vector<Scalar> varcmp(9);
    varcmp << static_cast<Scalar>(0.8), static_cast<Scalar>(1.1),
        static_cast<Scalar>(0.55), static_cast<Scalar>(1.35),
        static_cast<Scalar>(0.85), static_cast<Scalar>(-0.42),
        static_cast<Scalar>(0.5), static_cast<Scalar>(0.6),
        static_cast<Scalar>(0.1);
    const Dense informationDense = correlationInformation(9);

    Vector<Scalar> rg;
    Vector<Scalar> rgVariance;
    std::vector<std::string> names{"existing"};
    BivariateREML::calculateCorrelation(varcmp, denseToScalar<Scalar>(informationDense),
                                        layout, rg, rgVariance, names);

    const Dense varcmpDense = scalarToDense(varcmp);
    if (!check(rg.size() == 2 && rgVariance.size() == 2,
               "multiple correlation vectors have the wrong size")) return false;
    if (!check(names.size() == 3 && names[0] == "existing" &&
                   names[1] == "rG1" && names[2] == "rG2",
               "multiple correlation names were not appended")) return false;
    for (int i = 0; i < 2; i++) {
        const double expectedRg =
            varcmpDense(layout.covariance[i], 0) /
            std::sqrt(varcmpDense(layout.trait1[i], 0) *
                      varcmpDense(layout.trait2[i], 0));
        const double expectedVariance =
            correlationVarianceOracle(varcmpDense, informationDense, layout, i);
        if (!checkClose(static_cast<double>(rg[i]), expectedRg, tolerance,
                        "multiple genetic correlation differs")) return false;
        if (!checkClose(static_cast<double>(rgVariance[i]), expectedVariance,
                        tolerance,
                        "multiple genetic correlation variance differs")) return false;
    }
    return true;
}

template <typename Scalar>
bool testCalculateNonPositiveProduct(double tolerance) {
    const BivariateREML::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    const Dense informationDense = correlationInformation(6);
    const double values[2][3] = {{0.0, 1.2, 0.4}, {-0.8, 1.2, 0.4}};

    for (const auto& row : values) {
        Vector<Scalar> varcmp(6);
        varcmp << static_cast<Scalar>(row[0]),
            static_cast<Scalar>(row[1]), static_cast<Scalar>(row[2]),
            static_cast<Scalar>(0.5), static_cast<Scalar>(0.6),
            static_cast<Scalar>(0.1);
        Vector<Scalar> rg;
        Vector<Scalar> rgVariance;
        std::vector<std::string> names;
        BivariateREML::calculateCorrelation(
            varcmp, denseToScalar<Scalar>(informationDense), layout, rg,
            rgVariance, names);
        if (!check(rg.size() == 1 && rgVariance.size() == 1,
                   "non-positive product vectors have the wrong size")) return false;
        if (!check(static_cast<double>(rg[0]) == 0.0,
                   "non-positive product did not leave rg at zero")) return false;
        if (!check(static_cast<double>(rgVariance[0]) == 0.0,
                   "non-positive product did not leave the variance at zero")) {
            return false;
        }
        if (!checkClose(static_cast<double>(rgVariance[0]), 0.0, tolerance,
                        "non-positive product variance differs from zero")) {
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool testCalculateZeroCovariance(double tolerance) {
    const BivariateREML::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    Vector<Scalar> varcmp(6);
    varcmp << static_cast<Scalar>(0.9), static_cast<Scalar>(1.1),
        static_cast<Scalar>(0.0), static_cast<Scalar>(0.5),
        static_cast<Scalar>(0.6), static_cast<Scalar>(0.1);
    const Dense informationDense = correlationInformation(6);

    Vector<Scalar> rg;
    Vector<Scalar> rgVariance;
    std::vector<std::string> names;
    BivariateREML::calculateCorrelation(varcmp, denseToScalar<Scalar>(informationDense),
                                        layout, rg, rgVariance, names);

    return check(rg.size() == 1 && rgVariance.size() == 1,
                 "zero covariance vectors have the wrong size") &&
           check(static_cast<double>(rg[0]) == 0.0,
                 "zero covariance did not leave rg at zero") &&
           check(std::isnan(static_cast<double>(rgVariance[0])),
                 "zero covariance did not propagate a NaN variance") &&
           checkClose(static_cast<double>(rg[0]), 0.0, tolerance,
                      "zero covariance correlation differs from zero");
}

// Inputs chosen so that rounding sqrt(V1 V2) and covarianceValue / sqrt(V1 V2) to float
// changes both the correlation and its variance beyond 1e-8 relative.
bool testFloatScalarRounding() {
    const BivariateREML::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    const float V1 = 0.05f;
    const float V2 = 0.25f;
    const float covarianceValue = -0.1f;

    Vector<float> varcmp(6);
    varcmp << V1, V2, covarianceValue, 0.5f, 0.6f, 0.1f;
    Dense informationDense = Dense::Zero(6, 6);
    informationDense(0, 0) = 20.0;
    informationDense(0, 1) = informationDense(1, 0) = 3.0;
    informationDense(0, 2) = informationDense(2, 0) = -2.0;
    informationDense(1, 1) = 24.0;
    informationDense(1, 2) = informationDense(2, 1) = 4.0;
    informationDense(2, 2) = 18.0;
    informationDense(3, 3) = 0.7;
    informationDense(4, 4) = 0.8;
    informationDense(5, 5) = 0.2;
    Matrix<float> information = denseToScalar<float>(informationDense);

    Vector<float> rg;
    Vector<float> rgVariance;
    std::vector<std::string> names;
    BivariateREML::calculateCorrelation(varcmp, information, layout, rg, rgVariance,
                                        names);

    const Dense varcmpDense = scalarToDense(varcmp);
    const Dense informationFromScalar = scalarToDense(information);
    const double root = std::sqrt(varcmpDense(0, 0) * varcmpDense(1, 0));
    const float expectedRg =
        static_cast<float>(static_cast<double>(covarianceValue) /
                           static_cast<double>(static_cast<float>(root)));
    const double bracket =
        correlationVarianceOracle(varcmpDense, informationFromScalar, layout, 0) /
        ((varcmpDense(2, 0) / root) * (varcmpDense(2, 0) / root));
    const auto expectedVariance = static_cast<float>(
        static_cast<double>(expectedRg * expectedRg) * bracket);
    const auto promotedRg = static_cast<float>(varcmpDense(2, 0) / root);
    const auto promotedVariance = static_cast<float>(
        (varcmpDense(2, 0) / root) * (varcmpDense(2, 0) / root) * bracket);

    if (!check(std::abs(static_cast<double>(promotedRg - expectedRg)) >
                   1e-8 * std::max(1.0, std::abs(static_cast<double>(expectedRg))),
               "rounding fixture does not distinguish the correlation rounding")) {
        return false;
    }
    if (!check(std::abs(static_cast<double>(promotedVariance - expectedVariance)) >
                   1e-8 * std::max(1.0, std::abs(static_cast<double>(expectedVariance))),
               "rounding fixture does not distinguish the variance rounding")) {
        return false;
    }
    return checkClose(static_cast<double>(rg[0]), static_cast<double>(expectedRg),
                      1e-8, "float correlation lost the Scalar rounding") &&
           checkClose(static_cast<double>(rgVariance[0]),
                      static_cast<double>(expectedVariance), 1e-8,
                      "float correlation variance lost the Scalar rounding");
}

template <typename Scalar>
bool runConstrainTests(double tolerance) {
    return testConstrainSingle<Scalar>(tolerance) &&
           testConstrainPositiveDefinite<Scalar>(tolerance) &&
           testConstrainIgnoreResidual<Scalar>(tolerance) &&
           testConstrainBackwardOrder<Scalar>(tolerance);
}

template <typename Scalar>
bool runCalculateTests(double tolerance) {
    return testCalculateSingle<Scalar>(tolerance) &&
           testCalculateMultiple<Scalar>(tolerance) &&
           testCalculateNonPositiveProduct<Scalar>(tolerance) &&
           testCalculateZeroCovariance<Scalar>(tolerance);
}

template <typename Scalar>
bool runAll(double tolerance) {
    return testSpdNonContiguous<Scalar>(tolerance) &&
           testCholeskyFallback<Scalar>(tolerance) &&
           testLuEntryPoint<Scalar>(tolerance) &&
           testSparseOrderingAndSymmetry<Scalar>(tolerance) &&
           testGeneticComponentLayouts<Scalar>(tolerance) &&
           testResidualComponents<Scalar>(tolerance) &&
           testComponentPlanApplication<Scalar>(tolerance) &&
           testStackDesign<Scalar>() &&
           runConstrainTests<Scalar>(tolerance) &&
           runCalculateTests<Scalar>(tolerance) &&
           testUpdateFixedCorrelation<Scalar>(tolerance) &&
           testUpdateFixedCorrelationRebuild<Scalar>(tolerance);
}

} // namespace

int main() {
    bool passed = true;
    if (!testComponentPlans()) {
        std::cerr << "bivariate component plan checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<float>(2e-4)) {
        std::cerr << "float bivariate REML inversion checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<double>(1e-10)) {
        std::cerr << "double bivariate REML inversion checks failed" << std::endl;
        passed = false;
    }
    if (!testFloatScalarRounding()) {
        std::cerr << "float bivariate REML correlation rounding checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
