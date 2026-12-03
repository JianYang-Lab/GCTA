#include "analysis/reml/REMLInformation.h"
#include "analysis/reml/REMLUpdates.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cmath>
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
using Matrix = REMLUpdates::Matrix<Scalar>;

template <typename Scalar>
using Vector = REMLUpdates::Vector<Scalar>;

template <typename Scalar>
using Sparse = REMLUpdates::Sparse<Scalar>;

template <typename Scalar>
using Components = REMLUpdates::Components<Scalar>;

template <typename Scalar>
Matrix<Scalar> makeMatrix(std::initializer_list<std::initializer_list<double>> rows) {
    const auto rowCount = static_cast<int>(rows.size());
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

bool checkClose(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

template <typename Scalar>
bool checkVector(const Vector<Scalar>& actual, const Vector<Scalar>& expected,
                 double tolerance, const char* label) {
    if (!check(actual.size() == expected.size(), "vector dimensions differ")) return false;
    const int numValues = static_cast<int>(actual.size());
    for (int i = 0; i < numValues; i++) {
        if (!checkClose(static_cast<double>(actual[i]),
                        static_cast<double>(expected[i]), tolerance, label)) {
            std::cerr << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool checkExact(const Vector<Scalar>& actual, const Vector<Scalar>& expected,
                const char* label) {
    if (!check(actual.size() == expected.size(), "vector dimensions differ")) return false;
    const int numValues = static_cast<int>(actual.size());
    for (int i = 0; i < numValues; i++) {
        if (!check(actual[i] == expected[i], label)) {
            std::cerr << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool checkMatrix(const Matrix<Scalar>& actual, const Matrix<Scalar>& expected,
                 double tolerance, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            if (!checkClose(static_cast<double>(actual(i, j)),
                            static_cast<double>(expected(i, j)), tolerance, label)) {
                std::cerr << " at " << i << "," << j << std::endl;
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool checkMatrixExact(const Matrix<Scalar>& actual, const Matrix<Scalar>& expected,
                      const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            if (!check(actual(i, j) == expected(i, j), label)) {
                std::cerr << " at " << i << "," << j << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool checkDifferent(double left, double right, double margin, const char* message) {
    if (std::abs(left - right) > margin) return true;
    std::cerr << message << ": " << left << " is too close to " << right << std::endl;
    return false;
}

// Four symmetric, non-diagonal relatedness matrices. Index 1 is a decoy that
// is not part of the reduced models below.
template <typename Scalar>
std::vector<Matrix<Scalar>> makeComponents() {
    return {
        makeMatrix<Scalar>({{1.0, 0.2, 0.1, 0.0},
                            {0.2, 0.8, 0.3, 0.1},
                            {0.1, 0.3, 1.1, -0.2},
                            {0.0, 0.1, -0.2, 0.9}}),
        makeMatrix<Scalar>({{3.0, 0.5, -0.4, 0.2},
                            {0.5, 2.5, 0.1, -0.3},
                            {-0.4, 0.1, 3.2, 0.6},
                            {0.2, -0.3, 0.6, 2.8}}),
        makeMatrix<Scalar>({{0.5, -0.1, 0.2, 0.3},
                            {-0.1, 0.6, 0.0, -0.2},
                            {0.2, 0.0, 0.4, 0.1},
                            {0.3, -0.2, 0.1, 0.7}}),
        makeMatrix<Scalar>({{1.4, 0.6, 0.0, -0.5},
                            {0.6, 1.2, -0.3, 0.2},
                            {0.0, -0.3, 1.6, 0.4},
                            {-0.5, 0.2, 0.4, 1.0}})};
}

// Symmetric positive-definite projection. It is non-diagonal so that neither
// Py nor the information products can be reproduced by an elementwise shortcut.
template <typename Scalar>
Matrix<Scalar> makeProjection() {
    return makeMatrix<Scalar>({{1.2, 0.2, 0.1, 0.0},
                               {0.2, 0.9, 0.3, 0.1},
                               {0.1, 0.3, 1.1, -0.2},
                               {0.0, 0.1, -0.2, 1.0}});
}

template <typename Scalar>
Vector<Scalar> makePhenotype() {
    Vector<Scalar> result(4);
    result << static_cast<Scalar>(0.7), static_cast<Scalar>(-0.4),
        static_cast<Scalar>(1.1), static_cast<Scalar>(0.2);
    return result;
}

template <typename Scalar>
Components<Scalar> makeSparseComponents(
    const std::vector<Matrix<Scalar>>& components) {
    Components<Scalar> sparse;
    sparse.reserve(components.size());
    for (const Matrix<Scalar>& component : components) {
        Sparse<Scalar> matrix(component.sparseView());
        sparse.push_back(matrix);
    }
    return sparse;
}

template <typename Scalar>
Vector<Scalar> makePreviousVariance() {
    Vector<Scalar> result(3);
    result << static_cast<Scalar>(0.6), static_cast<Scalar>(0.35),
        static_cast<Scalar>(0.25);
    return result;
}

// Independent oracles below use explicit matrix products instead of the
// component-wise accumulation and OpenMP loops of the production routines.

template <typename Scalar>
Vector<Scalar> oraclePy(const Matrix<Scalar>& projection,
                        const Vector<Scalar>& phenotype) {
    return projection * phenotype;
}

template <typename Scalar, typename Components>
Vector<Scalar> oracleScores(const Matrix<Scalar>& projection,
                            const Vector<Scalar>& phenotype,
                            const Components& components,
                            const std::vector<int>& componentIndices) {
    const Vector<Scalar> Py = oraclePy(projection, phenotype);
    Vector<Scalar> scores(static_cast<int>(componentIndices.size()));
    for (std::size_t i = 0; i < componentIndices.size(); i++) {
        const Vector<Scalar> weighted = components[componentIndices[i]] * Py;
        scores(i) = Py.dot(weighted);
    }
    return scores;
}

template <typename Scalar, typename Components>
Vector<Scalar> oracleTraces(const Matrix<Scalar>& projection,
                            const Components& components,
                            const std::vector<int>& componentIndices) {
    Vector<Scalar> traces(static_cast<int>(componentIndices.size()));
    for (std::size_t i = 0; i < componentIndices.size(); i++) {
        traces(i) = (projection * components[componentIndices[i]]).trace();
    }
    return traces;
}

template <typename Scalar, typename Components>
Vector<Scalar> oracleExpectationMaximization(
    const Matrix<Scalar>& projection,
    const Vector<Scalar>& phenotype,
    const Components& components,
    const std::vector<int>& componentIndices,
    const Vector<Scalar>& previousVariance,
    int sampleCount) {
    const Vector<Scalar> Py = oraclePy(projection, phenotype);
    Vector<Scalar> expected(static_cast<int>(componentIndices.size()));
    for (std::size_t i = 0; i < componentIndices.size(); i++) {
        const Scalar trace = (projection * components[componentIndices[i]]).trace();
        const Vector<Scalar> weighted = components[componentIndices[i]] * Py;
        const Scalar score = Py.dot(weighted);
        const Scalar previous = previousVariance(i);
        expected(i) = previous - previous * previous * (trace - score) / sampleCount;
    }
    return expected;
}

template <typename Scalar, typename Components>
Matrix<Scalar> oracleAverageInformationProducts(
    const Matrix<Scalar>& projection,
    const Vector<Scalar>& phenotype,
    const Components& components,
    const std::vector<int>& componentIndices) {
    const Vector<Scalar> Py = oraclePy(projection, phenotype);
    Matrix<Scalar> products(projection.rows(),
                            static_cast<int>(componentIndices.size()));
    for (std::size_t i = 0; i < componentIndices.size(); i++) {
        products.col(i) = components[componentIndices[i]] * Py;
    }
    return products;
}

// The adapter contracts APy_i' * P * APy_j and halves it; build that matrix
// explicitly from the APy columns in oracle order.
template <typename Scalar>
Matrix<Scalar> oracleAverageInformation(const Matrix<Scalar>& projection,
                                        const Matrix<Scalar>& APy) {
    const Matrix<Scalar> weighted = projection * APy;
    return static_cast<Scalar>(0.5) * (APy.transpose() * weighted);
}

template <typename Scalar, typename Components>
Vector<Scalar> oracleAverageInformationGradient(
    const Matrix<Scalar>& projection,
    const Vector<Scalar>& phenotype,
    const Components& components,
    const std::vector<int>& componentIndices) {
    const Vector<Scalar> scores =
        oracleScores(projection, phenotype, components, componentIndices);
    const Vector<Scalar> traces =
        oracleTraces(projection, components, componentIndices);
    return -static_cast<Scalar>(0.5) * (traces - scores);
}

template <typename Scalar>
Vector<Scalar> oracleUpdate(const Vector<Scalar>& previousVariance,
                            const Vector<Scalar>& delta,
                            bool damped) {
    const Scalar step = damped ? static_cast<Scalar>(0.316) : static_cast<Scalar>(1.0);
    return previousVariance + step * delta;
}

// Raw Fisher information: trace(PA_i * PA_j) without the halving of the
// average-information matrix.
template <typename Scalar, typename Components>
Matrix<Scalar> oracleFisherInformation(const Matrix<Scalar>& projection,
                                       const Components& components,
                                       const std::vector<int>& componentIndices) {
    const auto componentCount = static_cast<int>(componentIndices.size());
    std::vector<Matrix<Scalar>> products;
    products.reserve(componentIndices.size());
    for (int index : componentIndices) products.push_back(projection * components[index]);

    Matrix<Scalar> information(componentCount, componentCount);
    for (int i = 0; i < componentCount; i++) {
        for (int j = 0; j < componentCount; j++) {
            information(i, j) = (products[i] * products[j]).trace();
        }
    }
    return information;
}

template <typename Scalar, typename Components>
Vector<Scalar> oracleFisherUpdate(const Matrix<Scalar>& projection,
                                  const Vector<Scalar>& phenotype,
                                  const Components& components,
                                  const std::vector<int>& componentIndices) {
    const Matrix<Scalar> information =
        oracleFisherInformation(projection, components, componentIndices);
    const Vector<Scalar> scores =
        oracleScores(projection, phenotype, components, componentIndices);
    return information.inverse() * scores;
}

template <typename Scalar>
bool testDenseExpectationMaximization(double tolerance) {
    const std::vector<Matrix<Scalar>> components = makeComponents<Scalar>();
    const Matrix<Scalar> projection = makeProjection<Scalar>();
    const Vector<Scalar> phenotype = makePhenotype<Scalar>();
    const Vector<Scalar> previousVariance = makePreviousVariance<Scalar>();
    const auto sampleCount = static_cast<int>(projection.cols());

    if (!check(projection.llt().info() == Eigen::Success,
               "dense projection fixture is not positive definite")) return false;

    const std::vector<int> reduced{0, 2};
    const Vector<Scalar> expected = oracleExpectationMaximization(
        projection, phenotype, components, reduced, previousVariance, sampleCount);
    Vector<Scalar> Py;
    Vector<Scalar> updated;
    REMLUpdates::expectationMaximization(projection, phenotype, components, reduced,
                                         previousVariance, sampleCount, Py, updated);
    if (!checkVector(Py, oraclePy(projection, phenotype), tolerance,
                     "dense EM Py differs")) return false;
    if (!checkVector(updated, expected, tolerance, "dense EM update differs")) return false;

    // Including the decoy instead of component 2 must change the second update
    // materially, so a hard-coded or misindexed component cannot pass.
    const Vector<Scalar> decoy =
        oracleExpectationMaximization(projection, phenotype, components,
                                      std::vector<int>{0, 1}, previousVariance,
                                      sampleCount);
    if (!checkDifferent(static_cast<double>(expected[1]),
                        static_cast<double>(decoy[1]), 0.1,
                        "dense EM fixture cannot distinguish decoy 1")) return false;

    const std::vector<int> ordered{2, 0, 3};
    const Vector<Scalar> orderedExpected = oracleExpectationMaximization(
        projection, phenotype, components, ordered, previousVariance, sampleCount);
    REMLUpdates::expectationMaximization(projection, phenotype, components, ordered,
                                         previousVariance, sampleCount, Py, updated);
    if (!checkVector(updated, orderedExpected, tolerance,
                     "dense EM ordered update differs")) return false;
    // Out-of-order slot 0 must report component 2, not component 0.
    if (!checkDifferent(static_cast<double>(orderedExpected[0]),
                        static_cast<double>(expected[0]), 0.05,
                        "dense EM fixture cannot distinguish component order")) return false;
    return true;
}

template <typename Scalar>
bool testSparseExpectationMaximization(double tolerance) {
    const std::vector<Matrix<Scalar>> components = makeComponents<Scalar>();
    const Components<Scalar> sparseComponents =
        makeSparseComponents(components);
    const Matrix<Scalar> projection = makeProjection<Scalar>();
    const Vector<Scalar> phenotype = makePhenotype<Scalar>();
    const Vector<Scalar> previousVariance = makePreviousVariance<Scalar>();
    const auto sampleCount = static_cast<int>(projection.cols());

    const std::vector<int> reduced{0, 2};
    const Vector<Scalar> expected = oracleExpectationMaximization(
        projection, phenotype, sparseComponents, reduced, previousVariance, sampleCount);
    Vector<Scalar> Py;
    Vector<Scalar> updated;
    REMLUpdates::expectationMaximization(projection, phenotype, sparseComponents,
                                         reduced, previousVariance, sampleCount,
                                         Py, updated);
    if (!checkVector(Py, oraclePy(projection, phenotype), tolerance,
                     "sparse EM Py differs")) return false;
    if (!checkVector(updated, expected, tolerance, "sparse EM update differs")) return false;

    const Vector<Scalar> decoy =
        oracleExpectationMaximization(projection, phenotype, sparseComponents,
                                      std::vector<int>{0, 1}, previousVariance,
                                      sampleCount);
    if (!checkDifferent(static_cast<double>(expected[1]),
                        static_cast<double>(decoy[1]), 0.1,
                        "sparse EM fixture cannot distinguish decoy 1")) return false;

    const std::vector<int> ordered{2, 0, 3};
    const Vector<Scalar> orderedExpected = oracleExpectationMaximization(
        projection, phenotype, sparseComponents, ordered, previousVariance, sampleCount);
    REMLUpdates::expectationMaximization(projection, phenotype, sparseComponents,
                                         ordered, previousVariance, sampleCount,
                                         Py, updated);
    if (!checkVector(updated, orderedExpected, tolerance,
                     "sparse EM ordered update differs")) return false;
    if (!checkDifferent(static_cast<double>(orderedExpected[0]),
                        static_cast<double>(expected[0]), 0.05,
                        "sparse EM fixture cannot distinguish component order")) return false;
    return true;
}

template <typename Scalar>
bool testDenseAverageInformation(double tolerance) {
    const std::vector<Matrix<Scalar>> components = makeComponents<Scalar>();
    const Matrix<Scalar> projection = makeProjection<Scalar>();
    const Vector<Scalar> phenotype = makePhenotype<Scalar>();
    const Vector<Scalar> previousVariance = makePreviousVariance<Scalar>();
    const Vector<Scalar> expectedPy = oraclePy(projection, phenotype);

    const std::vector<int> reduced{0, 2};
    const Matrix<Scalar> APy =
        oracleAverageInformationProducts(projection, phenotype, components, reduced);
    const Matrix<Scalar> information = oracleAverageInformation(projection, APy);
    const Matrix<Scalar> expectedInverse = information.inverse();
    const Vector<Scalar> gradient = oracleAverageInformationGradient(
        projection, phenotype, components, reduced);
    const Vector<Scalar> delta = expectedInverse * gradient;
    const Vector<Scalar> damped = oracleUpdate(previousVariance, delta, true);
    const Vector<Scalar> undamped = oracleUpdate(previousVariance, delta, false);

    double dampingGap = 0.0;
    const int numComponents = static_cast<int>(delta.size());
    for (int i = 0; i < numComponents; i++) {
        dampingGap = std::max(dampingGap,
                              std::abs(static_cast<double>(damped[i] - undamped[i])));
    }
    if (!check(dampingGap > 0.2, "dense AI fixture damping gap is too small")) {
        return false;
    }

    Matrix<Scalar> Hi(2, 2);
    Vector<Scalar> Py;
    Vector<Scalar> updated;
    if (!check(REMLUpdates::averageInformation(projection, phenotype, components,
                                               reduced, previousVariance, 1000.0, 0, Hi, Py, updated),
               "dense AI damped update failed")) return false;
    if (!checkVector(Py, expectedPy, tolerance, "dense AI Py differs")) return false;
    if (!checkMatrix(Hi, expectedInverse, tolerance,
                     "dense AI damped Hi differs")) return false;
    if (!checkVector(updated, damped, tolerance,
                     "dense AI damped update differs")) return false;
    // The update must be the damped one, not the full Newton step.
    if (!checkDifferent(static_cast<double>(updated[1]),
                        static_cast<double>(undamped[1]), 0.2,
                        "dense AI damping was not applied")) return false;

    if (!check(REMLUpdates::averageInformation(projection, phenotype, components,
                                               reduced, previousVariance, 0.5, 0, Hi, Py, updated),
               "dense AI undamped update failed")) return false;
    if (!checkVector(updated, undamped, tolerance,
                     "dense AI undamped update differs")) return false;
    if (!checkDifferent(static_cast<double>(updated[1]),
                        static_cast<double>(damped[1]), 0.2,
                        "dense AI damping was applied for dlogL <= 1")) return false;

    // Using decoy component 1 in the second slot changes the update materially.
    const std::vector<int> withDecoy{0, 1};
    const Matrix<Scalar> decoyAPy =
        oracleAverageInformationProducts(projection, phenotype, components, withDecoy);
    const Vector<Scalar> decoyDelta =
        oracleAverageInformation(projection, decoyAPy).inverse() * oracleAverageInformationGradient(projection, phenotype, components, withDecoy);
    const Vector<Scalar> decoyUpdate =
        oracleUpdate(previousVariance, decoyDelta, true);
    if (!checkDifferent(static_cast<double>(damped[1]),
                        static_cast<double>(decoyUpdate[1]), 0.2,
                        "dense AI fixture cannot distinguish decoy 1")) return false;

    // Non-contiguous, out-of-order components: slot 0 must report component 2.
    const std::vector<int> ordered{2, 0, 3};
    const Matrix<Scalar> orderedAPy =
        oracleAverageInformationProducts(projection, phenotype, components, ordered);
    const Matrix<Scalar> orderedInformation =
        oracleAverageInformation(projection, orderedAPy);
    const Matrix<Scalar> orderedInverse = orderedInformation.inverse();
    const Vector<Scalar> orderedGradient = oracleAverageInformationGradient(
        projection, phenotype, components, ordered);
    const Vector<Scalar> orderedDelta = orderedInverse * orderedGradient;
    const Vector<Scalar> orderedExpected =
        oracleUpdate(previousVariance, orderedDelta, true);
    if (!check(REMLUpdates::averageInformation(projection, phenotype, components,
                                               ordered, previousVariance, 1000.0, 0, Hi, Py, updated),
               "dense AI ordered update failed")) return false;
    if (!checkVector(updated, orderedExpected, tolerance,
                     "dense AI ordered update differs")) return false;
    if (!checkMatrix(Hi, orderedInverse, tolerance,
                     "dense AI ordered Hi differs")) return false;

    const std::vector<int> referenceOrder{0, 2, 3};
    const Vector<Scalar> referenceDelta =
        oracleAverageInformation(projection,
                                 oracleAverageInformationProducts(projection, phenotype, components,
                                                                  referenceOrder))
            .inverse() *
        oracleAverageInformationGradient(projection, phenotype, components,
                                         referenceOrder);
    const Vector<Scalar> referenceUpdate =
        oracleUpdate(previousVariance, referenceDelta, true);
    if (!checkDifferent(static_cast<double>(orderedExpected[0]),
                        static_cast<double>(referenceUpdate[0]), 0.2,
                        "dense AI fixture cannot distinguish component order")) return false;
    return true;
}

template <typename Scalar>
bool testSparseAverageInformation(double tolerance) {
    const std::vector<Matrix<Scalar>> components = makeComponents<Scalar>();
    const Components<Scalar> sparseComponents =
        makeSparseComponents(components);
    const Matrix<Scalar> projection = makeProjection<Scalar>();
    const Vector<Scalar> phenotype = makePhenotype<Scalar>();
    const Vector<Scalar> previousVariance = makePreviousVariance<Scalar>();
    const Vector<Scalar> expectedPy = oraclePy(projection, phenotype);

    const std::vector<int> reduced{0, 2};
    const Matrix<Scalar> APy = oracleAverageInformationProducts(
        projection, phenotype, sparseComponents, reduced);
    const Matrix<Scalar> expectedInverse = oracleAverageInformation(projection, APy).inverse();
    const Vector<Scalar> gradient = oracleAverageInformationGradient(
        projection, phenotype, sparseComponents, reduced);
    const Vector<Scalar> delta = expectedInverse * gradient;
    const Vector<Scalar> damped = oracleUpdate(previousVariance, delta, true);
    const Vector<Scalar> undamped = oracleUpdate(previousVariance, delta, false);

    Matrix<Scalar> Hi(2, 2);
    Vector<Scalar> Py;
    Vector<Scalar> updated;
    if (!check(REMLUpdates::averageInformation(projection, phenotype, sparseComponents,
                                               reduced, previousVariance, 1000.0, 0, Hi, Py, updated),
               "sparse AI damped update failed")) return false;
    if (!checkVector(Py, expectedPy, tolerance, "sparse AI Py differs")) return false;
    if (!checkMatrix(Hi, expectedInverse, tolerance,
                     "sparse AI damped Hi differs")) return false;
    if (!checkVector(updated, damped, tolerance,
                     "sparse AI damped update differs")) return false;
    if (!checkDifferent(static_cast<double>(updated[1]),
                        static_cast<double>(undamped[1]), 0.2,
                        "sparse AI damping was not applied")) return false;

    if (!check(REMLUpdates::averageInformation(projection, phenotype, sparseComponents,
                                               reduced, previousVariance, 0.5, 0, Hi, Py, updated),
               "sparse AI undamped update failed")) return false;
    if (!checkVector(updated, undamped, tolerance,
                     "sparse AI undamped update differs")) return false;
    if (!checkDifferent(static_cast<double>(updated[1]),
                        static_cast<double>(damped[1]), 0.2,
                        "sparse AI damping was applied for dlogL <= 1")) return false;

    const std::vector<int> withDecoy{0, 1};
    const Vector<Scalar> decoyDelta =
        oracleAverageInformation(projection,
                                 oracleAverageInformationProducts(projection, phenotype,
                                                                  sparseComponents, withDecoy))
            .inverse() *
        oracleAverageInformationGradient(projection, phenotype, sparseComponents,
                                         withDecoy);
    const Vector<Scalar> decoyUpdate =
        oracleUpdate(previousVariance, decoyDelta, true);
    if (!checkDifferent(static_cast<double>(damped[1]),
                        static_cast<double>(decoyUpdate[1]), 0.2,
                        "sparse AI fixture cannot distinguish decoy 1")) return false;

    const std::vector<int> ordered{2, 0, 3};
    const Matrix<Scalar> orderedInverse = oracleAverageInformation(projection,
                                                                   oracleAverageInformationProducts(projection, phenotype, sparseComponents,
                                                                                                    ordered))
                                              .inverse();
    const Vector<Scalar> orderedDelta = orderedInverse * oracleAverageInformationGradient(projection, phenotype, sparseComponents,
                                                                                          ordered);
    const Vector<Scalar> orderedExpected =
        oracleUpdate(previousVariance, orderedDelta, true);
    if (!check(REMLUpdates::averageInformation(projection, phenotype, sparseComponents,
                                               ordered, previousVariance, 1000.0, 0, Hi, Py, updated),
               "sparse AI ordered update failed")) return false;
    if (!checkVector(updated, orderedExpected, tolerance,
                     "sparse AI ordered update differs")) return false;
    if (!checkMatrix(Hi, orderedInverse, tolerance,
                     "sparse AI ordered Hi differs")) return false;

    const std::vector<int> referenceOrder{0, 2, 3};
    const Vector<Scalar> referenceDelta =
        oracleAverageInformation(projection,
                                 oracleAverageInformationProducts(projection, phenotype, sparseComponents,
                                                                  referenceOrder))
            .inverse() *
        oracleAverageInformationGradient(projection, phenotype, sparseComponents,
                                         referenceOrder);
    const Vector<Scalar> referenceUpdate =
        oracleUpdate(previousVariance, referenceDelta, true);
    if (!checkDifferent(static_cast<double>(orderedExpected[0]),
                        static_cast<double>(referenceUpdate[0]), 0.2,
                        "sparse AI fixture cannot distinguish component order")) return false;
    return true;
}

template <typename Scalar, typename Components>
bool checkFisherScoring(const Matrix<Scalar>& projection,
                        const Vector<Scalar>& phenotype,
                        const Components& components,
                        const std::vector<int>& indices,
                        double tolerance) {
    const Matrix<Scalar> expectedInformation =
        oracleFisherInformation(projection, components, indices);
    const Matrix<Scalar> expectedInverse = expectedInformation.inverse();
    const Vector<Scalar> scores =
        oracleScores(projection, phenotype, components, indices);
    const Vector<Scalar> expectedUpdate = expectedInverse * scores;

    // Adapter-style sequence: REMLInformation builds and inverts the raw Fisher
    // information, then REMLUpdates applies it to the score vector.
    Matrix<Scalar> information;
    REMLInformation::fisherInformation(projection, components, indices, information);
    if (!check(REMLInformation::invert(information, 0),
               "adapter-style Fisher inversion failed")) return false;
    if (!checkMatrix(information, expectedInverse, tolerance,
                     "adapter-style Fisher inverse differs")) return false;
    const Matrix<Scalar> supplied = information;

    Vector<Scalar> Py;
    Vector<Scalar> updated;
    REMLUpdates::fisherScoring(projection, phenotype, components, indices,
                               information, Py, updated);
    if (!checkVector(Py, oraclePy(projection, phenotype), tolerance,
                     "Fisher Py differs")) return false;
    if (!checkVector(updated, expectedUpdate, tolerance,
                     "Fisher update differs")) return false;
    return checkMatrixExact(information, supplied,
                            "Fisher scoring modified the supplied inverse");
}

template <typename Scalar>
bool testDenseFisherScoring(double tolerance) {
    const std::vector<Matrix<Scalar>> components = makeComponents<Scalar>();
    const Matrix<Scalar> projection = makeProjection<Scalar>();
    const Vector<Scalar> phenotype = makePhenotype<Scalar>();

    const std::vector<int> reduced{0, 2};
    if (!checkFisherScoring(projection, phenotype, components, reduced, tolerance)) {
        return false;
    }
    const Vector<Scalar> expected = oracleFisherUpdate(
        projection, phenotype, components, reduced);

    const std::vector<int> ordered{2, 0, 3};
    if (!checkFisherScoring(projection, phenotype, components, ordered, tolerance)) {
        return false;
    }
    const Vector<Scalar> orderedExpected = oracleFisherUpdate(
        projection, phenotype, components, ordered);
    const Vector<Scalar> referenceExpected = oracleFisherUpdate(
        projection, phenotype, components, std::vector<int>{0, 2, 3});
    if (!checkDifferent(static_cast<double>(orderedExpected[0]),
                        static_cast<double>(referenceExpected[0]), 0.3,
                        "dense Fisher fixture cannot distinguish component order")) {
        return false;
    }

    // Decoy guard: slot 0's update changes materially if component 1 replaces
    // component 2 in the information products.
    const Vector<Scalar> decoyExpected = oracleFisherUpdate(
        projection, phenotype, components, std::vector<int>{0, 1});
    if (!checkDifferent(static_cast<double>(expected[0]),
                        static_cast<double>(decoyExpected[0]), 0.3,
                        "dense Fisher fixture cannot distinguish decoy 1")) return false;
    return true;
}

template <typename Scalar>
bool testSparseFisherScoring(double tolerance) {
    const std::vector<Matrix<Scalar>> components = makeComponents<Scalar>();
    const Components<Scalar> sparseComponents =
        makeSparseComponents(components);
    const Matrix<Scalar> projection = makeProjection<Scalar>();
    const Vector<Scalar> phenotype = makePhenotype<Scalar>();

    const std::vector<int> reduced{0, 2};
    if (!checkFisherScoring(projection, phenotype, sparseComponents, reduced,
                            tolerance)) return false;
    const Vector<Scalar> expected = oracleFisherUpdate(
        projection, phenotype, sparseComponents, reduced);

    const std::vector<int> ordered{2, 0, 3};
    if (!checkFisherScoring(projection, phenotype, sparseComponents, ordered,
                            tolerance)) return false;
    const Vector<Scalar> orderedExpected = oracleFisherUpdate(
        projection, phenotype, sparseComponents, ordered);
    const Vector<Scalar> referenceExpected = oracleFisherUpdate(
        projection, phenotype, sparseComponents, std::vector<int>{0, 2, 3});
    if (!checkDifferent(static_cast<double>(orderedExpected[0]),
                        static_cast<double>(referenceExpected[0]), 0.3,
                        "sparse Fisher fixture cannot distinguish component order")) {
        return false;
    }

    const Vector<Scalar> decoyExpected = oracleFisherUpdate(
        projection, phenotype, sparseComponents, std::vector<int>{0, 1});
    if (!checkDifferent(static_cast<double>(expected[0]),
                        static_cast<double>(decoyExpected[0]), 0.3,
                        "sparse Fisher fixture cannot distinguish decoy 1")) return false;
    return true;
}

template <typename Scalar, typename Components>
bool checkSingularAverageInformation(const Matrix<Scalar>& projection,
                                     const Vector<Scalar>& phenotype,
                                     const Components& components,
                                     const Vector<Scalar>& previousVariance,
                                     double tolerance) {
    // The last component is zero and is paired with component 0. Its APy
    // column is exactly zero, so the AI information is exactly singular.
    const std::vector<int> indices{0, static_cast<int>(components.size()) - 1};
    Vector<Scalar> Py;
    Vector<Scalar> updated(2);
    updated << static_cast<Scalar>(123.0), static_cast<Scalar>(-45.0);
    const Vector<Scalar> sentinel = updated;

    Matrix<Scalar> Hi;
    if (!check(!REMLUpdates::averageInformation(projection, phenotype, components,
                                                indices, previousVariance, 1000.0, 0, Hi, Py, updated),
               "singular AI information was reported invertible")) return false;
    if (!checkExact(updated, sentinel,
                    "singular AI information modified the variance estimate")) {
        return false;
    }
    return checkVector(Py, oraclePy(projection, phenotype), tolerance,
                       "singular AI Py differs");
}

template <typename Scalar>
bool testSingularAverageInformation(double tolerance) {
    const std::vector<Matrix<Scalar>> components = makeComponents<Scalar>();
    std::vector<Matrix<Scalar>> denseComponents = components;
    denseComponents.push_back(Matrix<Scalar>::Zero(4, 4));
    const Matrix<Scalar> projection = makeProjection<Scalar>();
    const Vector<Scalar> phenotype = makePhenotype<Scalar>();
    const Vector<Scalar> previousVariance =
        makePreviousVariance<Scalar>().head(2);

    if (!checkSingularAverageInformation(projection, phenotype, denseComponents,
                                         previousVariance, tolerance)) return false;

    const Components<Scalar> sparseComponents =
        makeSparseComponents(denseComponents);
    return checkSingularAverageInformation(projection, phenotype, sparseComponents,
                                           previousVariance, tolerance);
}

template <typename Scalar>
bool runAll(double tolerance) {
    return testDenseExpectationMaximization<Scalar>(tolerance) &&
           testSparseExpectationMaximization<Scalar>(tolerance) &&
           testDenseAverageInformation<Scalar>(tolerance) &&
           testSparseAverageInformation<Scalar>(tolerance) &&
           testDenseFisherScoring<Scalar>(tolerance) &&
           testSparseFisherScoring<Scalar>(tolerance) &&
           testSingularAverageInformation<Scalar>(tolerance);
}

} // namespace

int main() {
    bool passed = true;
    if (!runAll<float>(2e-4)) {
        std::cerr << "float REML update checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<double>(1e-11)) {
        std::cerr << "double REML update checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
