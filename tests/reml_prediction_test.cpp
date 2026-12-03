#include "analysis/reml/REMLPrediction.h"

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

bool checkClose(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

template <typename Scalar>
using Matrix = REMLPrediction::Matrix<Scalar>;

template <typename Scalar>
using Vector = REMLPrediction::Vector<Scalar>;

template <typename Scalar>
using Sparse = REMLPrediction::Sparse<Scalar>;

template <typename Scalar>
using Components = REMLPrediction::Components<Scalar>;

using Grid = std::vector<std::vector<double>>;

template <typename Scalar>
Matrix<Scalar> makeMatrix(std::initializer_list<std::initializer_list<double>> rows) {
    const auto rowCount = static_cast<int>(rows.size());
    const int columnCount = rowCount == 0 ? 0 : static_cast<int>(rows.begin()->size());
    Matrix<Scalar> result(rowCount, columnCount);
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double entry : values) result(row, column++) = static_cast<Scalar>(entry);
        row++;
    }
    return result;
}

// A symmetric component whose diagonal and off-diagonal entries are distinct
// for every scale, so using the wrong component index is visible.
template <typename Scalar>
Matrix<Scalar> makeComponent(int size, double scale, double offScale) {
    Matrix<Scalar> result(size, size);
    for (int row = 0; row < size; row++) {
        for (int column = 0; column < size; column++) {
            double entry = 0.0;
            if (row == column) entry = scale * (1.0 + 0.1 * row);
            else if ((row + column) % 3 == 0) {
                entry = offScale / (1.0 + row + column);
            }
            result(row, column) = static_cast<Scalar>(entry);
        }
    }
    return result;
}

template <typename Scalar>
Sparse<Scalar> makeSparse(const Matrix<Scalar>& matrix) {
    Sparse<Scalar> result(matrix.rows(), matrix.cols());
    for (int row = 0; row < matrix.rows(); row++) {
        for (int column = 0; column < matrix.cols(); column++) {
            if (matrix(row, column) != static_cast<Scalar>(0.0)) {
                result.coeffRef(row, column) = matrix(row, column);
            }
        }
    }
    result.makeCompressed();
    return result;
}

template <typename Scalar>
std::vector<double> toValues(const Vector<Scalar>& vector) {
    std::vector<double> values(static_cast<size_t>(vector.size()));
    const int numValues = static_cast<int>(vector.size());
    for (int i = 0; i < numValues; i++) {
        values[static_cast<size_t>(i)] = static_cast<double>(vector[i]);
    }
    return values;
}

template <typename Scalar>
Grid toGrid(const Matrix<Scalar>& matrix) {
    Grid grid(static_cast<size_t>(matrix.rows()),
              std::vector<double>(static_cast<size_t>(matrix.cols()), 0.0));
    for (int row = 0; row < matrix.rows(); row++) {
        for (int column = 0; column < matrix.cols(); column++) {
            grid[static_cast<size_t>(row)][static_cast<size_t>(column)] =
                static_cast<double>(matrix(row, column));
        }
    }
    return grid;
}

template <typename Scalar>
std::vector<Grid> toGrid(const std::vector<Matrix<Scalar>>& components) {
    std::vector<Grid> grids;
    for (const Matrix<Scalar>& component : components) grids.push_back(toGrid(component));
    return grids;
}

template <typename Scalar>
std::vector<Grid> toGrid(const Components<Scalar>& components) {
    std::vector<Grid> grids;
    for (const Sparse<Scalar>& component : components) {
        Grid grid(static_cast<size_t>(component.rows()),
                  std::vector<double>(static_cast<size_t>(component.cols()), 0.0));
        for (int k = 0; k < component.outerSize(); k++) {
            for (typename Sparse<Scalar>::InnerIterator it(component, k); it; ++it) {
                grid[static_cast<size_t>(it.row())][static_cast<size_t>(it.col())] =
                    static_cast<double>(it.value());
            }
        }
        grids.push_back(grid);
    }
    return grids;
}

// (A * py) * variance for every selected component, accumulated by direct
// scalar loops rather than by a matrix product.
Grid directRandomEffects(const std::vector<Grid>& components,
                         const std::vector<int>& componentIndices,
                         const std::vector<double>& py,
                         const std::vector<double>& variance) {
    const size_t sampleCount = py.size();
    Grid result(sampleCount, std::vector<double>(componentIndices.size(), 0.0));
    for (size_t i = 0; i < componentIndices.size(); i++) {
        const Grid& component = components[static_cast<size_t>(componentIndices[i])];
        for (size_t row = 0; row < sampleCount; row++) {
            double sum = 0.0;
            for (size_t column = 0; column < sampleCount; column++) {
                sum += component[row][column] * py[column];
            }
            result[row][i] = sum * variance[i];
        }
    }
    return result;
}

std::vector<double> directFixedEffects(const Grid& inverseXtVX,
                                       const Grid& inverseVX,
                                       const std::vector<double>& phenotype) {
    const size_t coefficientCount = inverseXtVX.size();
    const size_t sampleCount = phenotype.size();
    std::vector<double> xtPhenotype(coefficientCount, 0.0);
    for (size_t i = 0; i < coefficientCount; i++) {
        for (size_t row = 0; row < sampleCount; row++) {
            xtPhenotype[i] += inverseVX[row][i] * phenotype[row];
        }
    }
    std::vector<double> result(coefficientCount, 0.0);
    for (size_t i = 0; i < coefficientCount; i++) {
        for (size_t j = 0; j < coefficientCount; j++) {
            result[i] += inverseXtVX[i][j] * xtPhenotype[j];
        }
    }
    return result;
}

struct DirectCrossValidation {
    std::vector<double> fixedEffects;
    Grid bBlups;
    Grid cvBlups;
};

// Every intermediate of the leave-one-out formulas, assembled by explicit
// loops: xt = inverseXtVX * inverseVX^T, the projection diagonal, the fixed
// effects, the centered residual and each leave-one-out BLUP column.
DirectCrossValidation directCrossValidation(
    const std::vector<Grid>& components, const std::vector<int>& componentIndices,
    const Grid& inverseV, const Grid& inverseVX, const Grid& inverseXtVX,
    const Grid& covariates, const std::vector<double>& phenotype,
    const std::vector<double>& variance) {
    const size_t sampleCount = phenotype.size();
    const size_t coefficientCount = inverseXtVX.size();
    const size_t componentCount = componentIndices.size();

    Grid xt(coefficientCount, std::vector<double>(sampleCount, 0.0));
    for (size_t i = 0; i < coefficientCount; i++) {
        for (size_t column = 0; column < sampleCount; column++) {
            for (size_t k = 0; k < coefficientCount; k++) {
                xt[i][column] += inverseXtVX[i][k] * inverseVX[column][k];
            }
        }
    }

    DirectCrossValidation result;
    result.fixedEffects.assign(coefficientCount, 0.0);
    for (size_t i = 0; i < coefficientCount; i++) {
        for (size_t column = 0; column < sampleCount; column++) {
            result.fixedEffects[i] += xt[i][column] * phenotype[column];
        }
    }

    Grid xProjection(sampleCount, std::vector<double>(sampleCount, 0.0));
    for (size_t row = 0; row < sampleCount; row++) {
        for (size_t i = 0; i < sampleCount; i++) {
            for (size_t k = 0; k < coefficientCount; k++) {
                xProjection[row][i] += covariates[row][k] * xt[k][i];
            }
        }
    }

    std::vector<double> projectionDiagonal(sampleCount, 0.0);
    std::vector<double> fixedEffectPrediction(sampleCount, 0.0);
    std::vector<double> leaveOneOutPrediction(sampleCount, 0.0);
    std::vector<double> residual(sampleCount, 0.0);
    for (size_t row = 0; row < sampleCount; row++) {
        projectionDiagonal[row] = xProjection[row][row];
        for (size_t column = 0; column < sampleCount; column++) {
            fixedEffectPrediction[row] += xProjection[row][column] * phenotype[column];
        }
        leaveOneOutPrediction[row] =
            (fixedEffectPrediction[row] - projectionDiagonal[row] * phenotype[row]) /
            (1.0 - projectionDiagonal[row]);
        residual[row] = phenotype[row] - leaveOneOutPrediction[row];
    }
    double mean = 0.0;
    for (double value : residual) mean += value;
    mean /= static_cast<double>(sampleCount);
    std::vector<double> centered(sampleCount, 0.0);
    for (size_t row = 0; row < sampleCount; row++) centered[row] = residual[row] - mean;

    std::vector<double> base(sampleCount, 0.0);
    for (size_t row = 0; row < sampleCount; row++) {
        for (size_t column = 0; column < sampleCount; column++) {
            base[row] += inverseV[row][column] * centered[column];
        }
    }

    result.bBlups.assign(sampleCount, std::vector<double>(componentCount, 0.0));
    result.cvBlups.assign(sampleCount, std::vector<double>(componentCount, 0.0));
    for (size_t i = 0; i < componentCount; i++) {
        const Grid& component = components[static_cast<size_t>(componentIndices[i])];
        for (size_t row = 0; row < sampleCount; row++) {
            result.bBlups[row][i] = base[row] * variance[i];
        }
        std::vector<double> blup(sampleCount, 0.0);
        for (size_t row = 0; row < sampleCount; row++) {
            for (size_t column = 0; column < sampleCount; column++) {
                blup[row] += component[row][column] * result.bBlups[column][i];
            }
        }
        std::vector<double> diagonal(sampleCount, 0.0);
        for (size_t column = 0; column < sampleCount; column++) {
            double product = 0.0;
            for (size_t row = 0; row < sampleCount; row++) {
                product += component[row][column] * inverseV[row][column];
            }
            diagonal[column] = product * variance[i];
        }
        for (size_t row = 0; row < sampleCount; row++) {
            result.cvBlups[row][i] =
                (blup[row] - diagonal[row] * centered[row]) / (1.0 - diagonal[row]);
        }
    }
    return result;
}

template <typename Scalar>
bool checkMatrix(const Matrix<Scalar>& actual, const Grid& expected,
                 double tolerance, const char* message) {
    if (static_cast<int>(expected.size()) != actual.rows() ||
        static_cast<int>(expected[0].size()) != actual.cols()) {
        std::cerr << message << ": shape mismatch" << std::endl;
        return false;
    }
    for (int row = 0; row < actual.rows(); row++) {
        for (int column = 0; column < actual.cols(); column++) {
            if (!checkClose(static_cast<double>(actual(row, column)),
                            expected[static_cast<size_t>(row)][static_cast<size_t>(column)],
                            tolerance, message)) return false;
        }
    }
    return true;
}

bool checkVector(const std::vector<double>& actual, const std::vector<double>& expected,
                 double tolerance, const char* message) {
    if (actual.size() != expected.size()) {
        std::cerr << message << ": size mismatch" << std::endl;
        return false;
    }
    for (size_t i = 0; i < actual.size(); i++) {
        if (!checkClose(actual[i], expected[i], tolerance, message)) return false;
    }
    return true;
}

// Four components with selected indices {2, 0}; the two decoys hold values an
// order of magnitude larger, so a positional lookup would show immediately.
std::vector<int> selectedIndices() {
    return {2, 0};
}

template <typename Scalar>
std::vector<Matrix<Scalar>> denseComponents(int size) {
    std::vector<Matrix<Scalar>> components;
    components.push_back(makeComponent<Scalar>(size, 0.30, 0.05));
    components.push_back(makeComponent<Scalar>(size, 9.00, 1.50));
    components.push_back(makeComponent<Scalar>(size, 0.55, 0.08));
    components.push_back(makeComponent<Scalar>(size, 17.0, 2.50));
    return components;
}

template <typename Scalar>
bool testDenseRandomEffects(double tolerance) {
    const int sampleCount = 6;
    const std::vector<Matrix<Scalar>> components = denseComponents<Scalar>(sampleCount);
    const std::vector<int> indices = selectedIndices();

    Vector<Scalar> py(sampleCount);
    py << static_cast<Scalar>(0.5), static_cast<Scalar>(-0.3),
        static_cast<Scalar>(0.8), static_cast<Scalar>(0.1),
        static_cast<Scalar>(-0.6), static_cast<Scalar>(0.2);
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.4), static_cast<Scalar>(0.7);

    const Matrix<Scalar> actual =
        REMLPrediction::randomEffects(components, indices, py, variance);
    if (!check(actual.rows() == sampleCount && actual.cols() == 2,
               "dense random effects shape")) return false;

    const Grid expected = directRandomEffects(
        toGrid(components), indices, toValues(py), toValues(variance));
    return checkMatrix(actual, expected, tolerance, "dense random effects value");
}

template <typename Scalar>
bool testSparseRandomEffects(double tolerance) {
    const int sampleCount = 6;
    const std::vector<Matrix<Scalar>> dense = denseComponents<Scalar>(sampleCount);
    Components<Scalar> components;
    for (const Matrix<Scalar>& component : dense) components.push_back(makeSparse(component));
    const std::vector<int> indices = selectedIndices();

    Vector<Scalar> py(sampleCount);
    py << static_cast<Scalar>(0.5), static_cast<Scalar>(-0.3),
        static_cast<Scalar>(0.8), static_cast<Scalar>(0.1),
        static_cast<Scalar>(-0.6), static_cast<Scalar>(0.2);
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.4), static_cast<Scalar>(0.7);

    const Matrix<Scalar> actual =
        REMLPrediction::randomEffects(components, indices, py, variance);
    if (!check(actual.rows() == sampleCount && actual.cols() == 2,
               "sparse random effects shape")) return false;

    const Grid expected = directRandomEffects(
        toGrid(components), indices, toValues(py), toValues(variance));
    return checkMatrix(actual, expected, tolerance, "sparse random effects value");
}

template <typename Scalar>
bool testFixedEffects(double tolerance) {
    const Matrix<Scalar> inverseXtVX = makeMatrix<Scalar>(
        {{0.050, 0.010, 0.000},
         {0.010, 0.040, 0.005},
         {0.000, 0.005, 0.060}});
    const Matrix<Scalar> inverseVX = makeMatrix<Scalar>(
        {{0.03, 0.10, -0.02},
         {-0.01, 0.04, 0.05},
         {0.02, -0.03, 0.06},
         {0.05, 0.01, 0.00},
         {-0.04, 0.02, 0.03},
         {0.01, -0.05, 0.04}});
    Vector<Scalar> phenotype(6);
    phenotype << static_cast<Scalar>(0.4), static_cast<Scalar>(-0.2),
        static_cast<Scalar>(1.1), static_cast<Scalar>(0.3),
        static_cast<Scalar>(-0.7), static_cast<Scalar>(0.5);

    const Vector<Scalar> actual =
        REMLPrediction::fixedEffects(inverseXtVX, inverseVX, phenotype);
    if (!check(actual.size() == 3, "fixed effects shape")) return false;

    const std::vector<double> expected =
        directFixedEffects(toGrid(inverseXtVX), toGrid(inverseVX), toValues(phenotype));
    return checkVector(toValues(actual), expected, tolerance, "fixed effects value");
}

template <typename Scalar>
bool testCrossValidatedBlup(double tolerance) {
    const int sampleCount = 7;
    const std::vector<Matrix<Scalar>> components = denseComponents<Scalar>(sampleCount);
    const std::vector<int> indices = selectedIndices();

    const Matrix<Scalar> covariates = makeMatrix<Scalar>(
        {{1.0, -1.5, 0.5},
         {1.0, -0.5, -1.0},
         {1.0, 0.0, 0.7},
         {1.0, 0.8, -0.3},
         {1.0, 1.2, 1.1},
         {1.0, -1.1, 0.2},
         {1.0, 0.3, -0.6}});
    Vector<Scalar> phenotype(sampleCount);
    phenotype << static_cast<Scalar>(0.9), static_cast<Scalar>(-0.4),
        static_cast<Scalar>(0.2), static_cast<Scalar>(1.3),
        static_cast<Scalar>(-0.8), static_cast<Scalar>(0.1),
        static_cast<Scalar>(0.6);

    const Matrix<Scalar> inverseVX = makeMatrix<Scalar>(
        {{0.02, 0.01, -0.03},
         {-0.01, 0.04, 0.02},
         {0.03, -0.02, 0.01},
         {0.00, 0.03, -0.01},
         {-0.02, 0.01, 0.04},
         {0.01, -0.04, 0.02},
         {0.04, 0.02, -0.02}});
    const Matrix<Scalar> inverseXtVX = makeMatrix<Scalar>(
        {{0.05, 0.002, -0.001},
         {0.002, 0.04, 0.001},
         {-0.001, 0.001, 0.06}});

    Matrix<Scalar> inverseV(sampleCount, sampleCount);
    for (int row = 0; row < sampleCount; row++) {
        for (int column = 0; column < sampleCount; column++) {
            const double entry = row == column
                                     ? 0.30 + 0.02 * row
                                     : 0.02 / (1.0 + std::abs(row - column));
            inverseV(row, column) = static_cast<Scalar>(entry);
        }
    }
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.45), static_cast<Scalar>(0.65);

    const REMLPrediction::CrossValidatedBlup<Scalar> actual =
        REMLPrediction::crossValidatedBLUP(components, indices, inverseV, inverseVX,
                                           inverseXtVX, covariates, phenotype, variance);
    if (!check(actual.fixedEffects.size() == 3, "cv fixed effects shape")) return false;
    if (!check(actual.bBlups.rows() == sampleCount && actual.bBlups.cols() == 2,
               "cv bBlups shape")) return false;
    if (!check(actual.cvBlups.rows() == sampleCount && actual.cvBlups.cols() == 2,
               "cv cvBlups shape")) return false;

    const DirectCrossValidation expected =
        directCrossValidation(toGrid(components), indices, toGrid(inverseV),
                              toGrid(inverseVX), toGrid(inverseXtVX),
                              toGrid(covariates), toValues(phenotype),
                              toValues(variance));
    if (!checkVector(toValues(actual.fixedEffects), expected.fixedEffects,
                     tolerance, "cv fixed effects value")) return false;
    if (!checkMatrix(actual.bBlups, expected.bBlups, tolerance,
                     "cv bBlups value")) return false;
    return checkMatrix(actual.cvBlups, expected.cvBlups, tolerance,
                       "cv cvBlups value");
}

} // namespace

int main() {
    bool ok = true;
    ok = testDenseRandomEffects<float>(1e-5) && ok;
    ok = testDenseRandomEffects<double>(1e-12) && ok;
    ok = testSparseRandomEffects<float>(1e-5) && ok;
    ok = testSparseRandomEffects<double>(1e-12) && ok;
    ok = testFixedEffects<float>(1e-5) && ok;
    ok = testFixedEffects<double>(1e-12) && ok;
    ok = testCrossValidatedBlup<float>(1e-5) && ok;
    ok = testCrossValidatedBlup<double>(1e-12) && ok;
    return ok ? 0 : 1;
}
