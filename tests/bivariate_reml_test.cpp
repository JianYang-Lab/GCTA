#include "analysis/BivariateREML.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <vector>

namespace {

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template<typename Scalar>
using Matrix = BivariateREML::Matrix<Scalar>;

template<typename Scalar>
using Vector = BivariateREML::Vector<Scalar>;

template<typename Scalar>
using Sparse = BivariateREML::Sparse<Scalar>;

using Dense = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>;

template<typename Scalar>
Sparse<Scalar> makeSparse(std::initializer_list<std::initializer_list<double>> rows) {
    Sparse<Scalar> result(static_cast<int>(rows.size()),
                          rows.size() == 0 ? 0 : static_cast<int>(rows.begin()->size()));
    int row = 0;
    for(const auto &values : rows) {
        int column = 0;
        for(double value : values) {
            if(value != 0.0) result.coeffRef(row, column) = static_cast<Scalar>(value);
            column++;
        }
        row++;
    }
    result.makeCompressed();
    return result;
}

template<typename Scalar>
Dense denseComponent(const Sparse<Scalar> &component) {
    Dense dense = Dense::Zero(component.rows(), component.cols());
    for(int k = 0; k < component.outerSize(); k++) {
        for(typename Sparse<Scalar>::InnerIterator it(component, k); it; ++it) {
            dense(it.row(), it.col()) = static_cast<double>(it.value());
        }
    }
    return dense;
}

// Independent dense V from the selected sparse components, without Eigen's
// sparse matrix product and without the module under test.
template<typename Scalar>
Dense formV(const std::vector<Sparse<Scalar>> &components,
            const std::vector<int> &componentIndices,
            const Vector<Scalar> &variance) {
    const int sampleCount = components.empty() ? 0 : components[0].rows();
    Dense total = Dense::Zero(sampleCount, sampleCount);
    for(int i = 0; i < static_cast<int>(componentIndices.size()); i++) {
        total += denseComponent(components[componentIndices[i]]) *
            static_cast<double>(variance[i]);
    }
    return total;
}

Dense minorOf(const Dense &source, int row, int column) {
    Dense minor(source.rows() - 1, source.cols() - 1);
    int minorRow = 0;
    for(int i = 0; i < source.rows(); i++) {
        if(i == row) continue;
        int minorColumn = 0;
        for(int j = 0; j < source.cols(); j++) {
            if(j == column) continue;
            minor(minorRow, minorColumn++) = source(i, j);
        }
        minorRow++;
    }
    return minor;
}

// Laplace cofactor expansion: independent of Eigen's factorisations and of
// LAPACK.
double determinant(const Dense &source) {
    if(source.rows() == 1) return source(0, 0);
    if(source.rows() == 2) {
        return source(0, 0) * source(1, 1) - source(0, 1) * source(1, 0);
    }
    double result = 0.0;
    for(int j = 0; j < source.cols(); j++) {
        const double sign = (j % 2 == 0) ? 1.0 : -1.0;
        result += sign * source(0, j) * determinant(minorOf(source, 0, j));
    }
    return result;
}

Dense inverseByCofactors(const Dense &source) {
    const double det = determinant(source);
    Dense result(source.rows(), source.cols());
    for(int i = 0; i < source.rows(); i++) {
        for(int j = 0; j < source.cols(); j++) {
            const double sign = ((i + j) % 2 == 0) ? 1.0 : -1.0;
            result(j, i) = sign * determinant(minorOf(source, i, j)) / det;
        }
    }
    return result;
}

template<typename Scalar>
bool checkMatrix(const Matrix<Scalar> &actual, const Dense &expected,
                 double tolerance, const char *label) {
    if(!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
              "matrix dimensions differ")) return false;
    for(int i = 0; i < actual.rows(); i++) {
        for(int j = 0; j < actual.cols(); j++) {
            const double actualValue = static_cast<double>(actual(i, j));
            const double expectedValue = expected(i, j);
            const double scale = std::max(1.0, std::abs(expectedValue));
            if(std::abs(actualValue - expectedValue) > tolerance * scale) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actualValue << " != " << expectedValue << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool checkDense(const Dense &actual, const Dense &expected,
                double tolerance, const char *label) {
    if(!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
              "dense matrix dimensions differ")) return false;
    for(int i = 0; i < actual.rows(); i++) {
        for(int j = 0; j < actual.cols(); j++) {
            const double scale = std::max(1.0, std::abs(expected(i, j)));
            if(std::abs(actual(i, j) - expected(i, j)) > tolerance * scale) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actual(i, j) << " != " << expected(i, j) << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool checkClose(double actual, double expected, double tolerance, const char *message) {
    if(std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

// SPD, non-contiguous component indices with unselected decoy components.
template<typename Scalar>
bool testSpdNonContiguous(double tolerance) {
    const int sampleCount = 4;
    const std::vector<Sparse<Scalar>> components{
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
    if(!check(BivariateREML::invertV(components, componentIndices, sampleCount,
                                     variance, inverse, logdet, method),
              "non-contiguous SPD inversion failed")) return false;
    if(!check(method == 0, "SPD inversion did not stay on the Cholesky method")) return false;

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
template<typename Scalar>
bool testCholeskyFallback(double tolerance) {
    const int sampleCount = 3;
    const std::vector<Sparse<Scalar>> components{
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
    if(!check(BivariateREML::invertV(components, componentIndices, sampleCount,
                                     variance, inverse, logdet, method),
              "indefinite inversion failed")) return false;
    if(!check(method == 1, "Cholesky failure did not switch to the LU method")) return false;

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
template<typename Scalar>
bool testLuEntryPoint(double tolerance) {
    const int sampleCount = 4;
    const std::vector<Sparse<Scalar>> choleskyComponents{
        makeSparse<Scalar>({{3.0, 0.5, 0.0, 0.0},
                            {0.5, 2.0, 0.0, 0.0},
                            {0.0, 0.0, 4.0, 1.0},
                            {0.0, 0.0, 1.0, 3.0}})};
    Vector<Scalar> choleskyVariance(1);
    choleskyVariance << static_cast<Scalar>(1.0);

    Matrix<Scalar> choleskyInverse;
    double choleskyLogdet = 0.0;
    int choleskyMethod = 0;
    if(!check(BivariateREML::invertV(choleskyComponents, {0}, sampleCount,
                                     choleskyVariance, choleskyInverse,
                                     choleskyLogdet, choleskyMethod),
              "preliminary Cholesky inversion failed")) return false;
    if(!check(choleskyMethod == 0, "preliminary inversion did not stay on Cholesky")) return false;

    const std::vector<Sparse<Scalar>> components{
        makeSparse<Scalar>({{4.0, 1.0, 0.0, 0.0},
                            {1.0, 4.0, 0.0, 0.0},
                            {0.0, 0.0, 2.0, 1.0},
                            {0.0, 0.0, 1.0, 2.0}})};
    Vector<Scalar> variance(1);
    variance << static_cast<Scalar>(1.0);

    Matrix<Scalar> inverse = choleskyInverse;
    double logdet = choleskyLogdet;
    int method = 1;
    if(!check(BivariateREML::invertV(components, {0}, sampleCount, variance,
                                     inverse, logdet, method),
              "LU entry-point inversion failed")) return false;
    if(!check(method == 1, "LU entry point was restored to the Cholesky method")) return false;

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
template<typename Scalar>
bool testSparseOrderingAndSymmetry(double tolerance) {
    const int sampleCount = 4;
    const std::vector<Sparse<Scalar>> components{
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
    if(!check(BivariateREML::invertV(components, componentIndices, sampleCount,
                                     variance, inverse, logdet, method),
              "ordered sparse inversion failed")) return false;
    if(!check(method == 0, "ordered sparse inversion left the Cholesky method")) return false;

    const Dense total = formV(components, componentIndices, variance);
    const Dense expected = inverseByCofactors(total);
    const double expectedLogdet = std::log(std::abs(determinant(total)));

    // formV walks componentIndices in order; recompute with the component
    // vector order reversed into {component1, component0} and confirm the same
    // dense V, so the selected order and variances are paired correctly.
    const std::vector<Sparse<Scalar>> reversedComponents{components[1], components[0]};
    Vector<Scalar> reversedVariance(2);
    reversedVariance << static_cast<Scalar>(0.75), static_cast<Scalar>(0.5);
    const Dense reversed = formV(reversedComponents, {0, 1}, reversedVariance);
    if(!checkDense(reversed, total, tolerance,
                   "reversed component order changed the dense V")) return false;

    for(int i = 0; i < sampleCount; i++) {
        for(int j = 0; j < sampleCount; j++) {
            if(inverse(i, j) != inverse(j, i)) {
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

template<typename Scalar>
bool runAll(double tolerance) {
    return testSpdNonContiguous<Scalar>(tolerance) &&
        testCholeskyFallback<Scalar>(tolerance) &&
        testLuEntryPoint<Scalar>(tolerance) &&
        testSparseOrderingAndSymmetry<Scalar>(tolerance);
}

}

int main() {
    bool passed = true;
    if(!runAll<float>(2e-4)) {
        std::cerr << "float bivariate REML inversion checks failed" << std::endl;
        passed = false;
    }
    if(!runAll<double>(1e-10)) {
        std::cerr << "double bivariate REML inversion checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
