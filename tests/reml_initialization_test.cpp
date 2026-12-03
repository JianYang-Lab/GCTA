#include "analysis/reml/REMLInitialization.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <type_traits>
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

bool checkDifferent(double actual, double alternative, double margin, const char* message) {
    if (std::abs(actual - alternative) > margin) return true;
    std::cerr << message << ": " << actual << " is too close to " << alternative << std::endl;
    return false;
}

template <typename Scalar>
bool checkVector(const REMLInitialization::Vector<Scalar>& actual,
                 const REMLInitialization::Vector<Scalar>& expected,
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
bool checkVectorExact(const REMLInitialization::Vector<Scalar>& actual,
                      const REMLInitialization::Vector<Scalar>& expected,
                      const char* label) {
    if (!check(actual.size() == expected.size(), "vector dimensions differ")) return false;
    const int numValues = static_cast<int>(actual.size());
    for (int i = 0; i < numValues; i++) {
        if (!(actual[i] == expected[i])) {
            std::cerr << label << ": " << actual[i] << " != " << expected[i]
                      << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

using Layout = REMLInitialization::Layout;

Layout univariateLayout(int componentCount) {
    Layout layout;
    layout.componentCount = componentCount;
    layout.trait1.resize(componentCount);
    for (int i = 0; i < componentCount; i++) layout.trait1[i] = i;
    return layout;
}

Layout bivariateLayout(const std::vector<int>& trait1, const std::vector<int>& trait2,
                       const std::vector<int>& covariance) {
    Layout layout;
    layout.trait1 = trait1;
    layout.trait2 = trait2;
    layout.covariance = covariance;
    layout.componentCount = static_cast<int>(trait1.size() + trait2.size() + covariance.size());
    return layout;
}

template <typename Scalar>
REMLInitialization::Vector<Scalar> initialize(
    const std::vector<double>& priorVariances,
    const std::vector<double>& priorProportions,
    double trait1Variance, double trait2Variance,
    const Layout& layout) {
    // A sentinel of the wrong size also proves that the routine resets the
    // output vector to the layout's component count.
    REMLInitialization::Vector<Scalar> result(1);
    result[0] = static_cast<Scalar>(-123.0);
    REMLInitialization::initialize(priorVariances, priorProportions, trait1Variance,
                                   trait2Variance, layout, result);
    return result;
}

// Independent oracles below restate the documented input formulas. They never
// call the module under test.

template <typename Scalar>
REMLInitialization::Vector<Scalar> oracleUnivariateDefault(double variance,
                                                           int componentCount) {
    REMLInitialization::Vector<Scalar> expected(componentCount);
    for (int i = 0; i < componentCount; i++) {
        expected[i] = static_cast<Scalar>(variance / componentCount);
    }
    return expected;
}

template <typename Scalar>
REMLInitialization::Vector<Scalar> oracleUnivariateAbsolute(
    double variance, const std::vector<double>& priorVariances,
    int componentCount) {
    REMLInitialization::Vector<Scalar> expected =
        REMLInitialization::Vector<Scalar>::Zero(componentCount);
    for (int i = 0; i + 1 < componentCount; i++) {
        expected[i] = static_cast<Scalar>(priorVariances[i]);
    }
    if (priorVariances.size() < static_cast<std::size_t>(componentCount)) {
        double copied = 0.0;
        for (int i = 0; i + 1 < componentCount; i++) {
            copied += static_cast<double>(expected[i]);
        }
        expected[componentCount - 1] = static_cast<Scalar>(variance - copied);
    } else {
        expected[componentCount - 1] =
            static_cast<Scalar>(priorVariances[componentCount - 1]);
    }
    return expected;
}

template <typename Scalar>
REMLInitialization::Vector<Scalar> oracleUnivariateProportional(
    double variance, const std::vector<double>& priorProportions,
    int componentCount) {
    REMLInitialization::Vector<Scalar> expected =
        REMLInitialization::Vector<Scalar>::Zero(componentCount);
    double total = 0.0;
    for (int i = 0; i + 1 < componentCount; i++) {
        expected[i] = static_cast<Scalar>(priorProportions[i] * variance);
        total += priorProportions[i];
    }
    expected[componentCount - 1] = static_cast<Scalar>((1.0 - total) * variance);
    return expected;
}

template <typename Scalar>
REMLInitialization::Vector<Scalar> oracleBivariateDefault(
    const Layout& layout, double trait1Variance, double trait2Variance) {
    REMLInitialization::Vector<Scalar> expected =
        REMLInitialization::Vector<Scalar>::Zero(layout.componentCount);
    for (int pos : layout.trait1) {
        expected[pos] = static_cast<Scalar>(trait1Variance / layout.trait1.size());
    }
    for (int pos : layout.trait2) {
        expected[pos] = static_cast<Scalar>(trait2Variance / layout.trait2.size());
    }
    for (std::size_t i = 0; i < layout.covariance.size(); i++) {
        // Scalar product and Scalar sqrt, matching the legacy expression order;
        // only the 0.5 multiply and the store widen to double/Scalar.
        expected[layout.covariance[i]] = static_cast<Scalar>(0.5 * std::sqrt(
                                                                       expected[layout.trait1[i]] * expected[layout.trait2[i]]));
    }
    return expected;
}

template <typename Scalar>
REMLInitialization::Vector<Scalar> oracleBivariateAbsolute(
    const std::vector<double>& priorVariances, int componentCount) {
    REMLInitialization::Vector<Scalar> expected(componentCount);
    for (int i = 0; i < componentCount; i++) {
        expected[i] = static_cast<Scalar>(priorVariances[i]);
    }
    return expected;
}

// Legacy bivariate proportional initialization: both traits' genetic
// proportions are scaled by trait 1's variance, trait 1's residual by trait 1's
// variance, trait 2's residual by trait 2's variance, and covariance
// proportions by sqrt(trait1Variance * trait2Variance).
template <typename Scalar>
REMLInitialization::Vector<Scalar> oracleBivariateProportional(
    const Layout& layout, const std::vector<double>& priorProportions,
    double trait1Variance, double trait2Variance) {
    REMLInitialization::Vector<Scalar> expected =
        REMLInitialization::Vector<Scalar>::Zero(layout.componentCount);
    double total = 0.0;
    for (std::size_t i = 0; i + 1 < layout.trait1.size(); i++) {
        const int pos = layout.trait1[i];
        expected[pos] = static_cast<Scalar>(priorProportions[pos] * trait1Variance);
        total += priorProportions[pos];
    }
    expected[layout.trait1.back()] = static_cast<Scalar>((1.0 - total) * trait1Variance);

    total = 0.0;
    for (std::size_t i = 0; i + 1 < layout.trait2.size(); i++) {
        const int pos = layout.trait2[i];
        expected[pos] = static_cast<Scalar>(priorProportions[pos] * trait1Variance);
        total += priorProportions[pos];
    }
    expected[layout.trait2.back()] = static_cast<Scalar>((1.0 - total) * trait2Variance);

    const double covarianceScale = std::sqrt(trait1Variance * trait2Variance);
    for (int pos : layout.covariance) {
        expected[pos] = static_cast<Scalar>(priorProportions[pos] * covarianceScale);
    }
    return expected;
}

template <typename Scalar>
bool testUnivariateDefault(double tolerance) {
    const int componentCount = 3;
    const double variance = 4.0;
    const Layout layout = univariateLayout(componentCount);

    const REMLInitialization::Vector<Scalar> actual =
        initialize<Scalar>({}, {}, variance, 0.0, layout);
    if (!checkVector(actual, oracleUnivariateDefault<Scalar>(variance, componentCount),
                     tolerance, "univariate default differs")) return false;

    const REMLInitialization::Vector<Scalar> single =
        initialize<Scalar>({}, {}, variance, 0.0, univariateLayout(1));
    if (!checkVector(single, oracleUnivariateDefault<Scalar>(variance, 1),
                     tolerance, "univariate single-component default differs")) return false;
    return true;
}

template <typename Scalar>
bool testUnivariateAbsolute(double tolerance) {
    const int componentCount = 3;
    const Layout layout = univariateLayout(componentCount);

    // Full absolute priors are copied verbatim, including the supplied
    // residual, so the phenotypic variance is unused.
    const double variance = 2.0;
    const std::vector<double> full{0.75, 0.5, 1.25};
    const REMLInitialization::Vector<Scalar> actual =
        initialize<Scalar>(full, {}, variance, 0.0, layout);
    if (!checkVector(actual, oracleUnivariateAbsolute<Scalar>(variance, full, componentCount),
                     tolerance, "univariate full absolute differs")) return false;
    if (!checkClose(static_cast<double>(actual[2]), 1.25, tolerance,
                    "univariate full absolute residual was not supplied verbatim")) return false;
    if (!checkDifferent(static_cast<double>(actual[2]), variance - full[0] - full[1], 0.2,
                        "univariate full absolute used the short-prior residual formula")) {
        return false;
    }

    // A short absolute prior vector (componentCount - 1 entries) derives the
    // residual as trait variance minus the copied components.
    const std::vector<double> shortPriors{0.75, 0.5};
    const REMLInitialization::Vector<Scalar> shortActual =
        initialize<Scalar>(shortPriors, {}, variance, 0.0, layout);
    if (!checkVector(shortActual,
                     oracleUnivariateAbsolute<Scalar>(variance, shortPriors, componentCount),
                     tolerance, "univariate short absolute differs")) return false;
    if (!checkClose(static_cast<double>(shortActual[2]), variance - 1.25, tolerance,
                    "univariate short absolute residual formula differs")) return false;

    // Absolute priors take precedence over non-empty proportional priors.
    const REMLInitialization::Vector<Scalar> priority =
        initialize<Scalar>(full, {0.1, 0.1}, variance, 0.0, layout);
    if (!checkVector(priority, oracleUnivariateAbsolute<Scalar>(variance, full, componentCount),
                     tolerance, "univariate absolute priority differs")) return false;
    return true;
}

template <typename Scalar>
bool testUnivariateProportional(double tolerance) {
    const int componentCount = 3;
    const Layout layout = univariateLayout(componentCount);
    const double variance = 4.0;

    const std::vector<double> proportions{0.25, 0.5};
    const REMLInitialization::Vector<Scalar> actual =
        initialize<Scalar>({}, proportions, variance, 0.0, layout);
    if (!checkVector(actual,
                     oracleUnivariateProportional<Scalar>(variance, proportions, componentCount),
                     tolerance, "univariate proportional differs")) return false;
    // residual = (1 - 0.25 - 0.5) * 4
    if (!checkClose(static_cast<double>(actual[2]), 1.0, tolerance,
                    "univariate proportional residual differs")) return false;

    // A prior sum of exactly 1.0 is legal and leaves a zero residual.
    const std::vector<double> boundary{0.25, 0.75};
    const REMLInitialization::Vector<Scalar> boundaryActual =
        initialize<Scalar>({}, boundary, variance, 0.0, layout);
    if (!checkVector(boundaryActual,
                     oracleUnivariateProportional<Scalar>(variance, boundary, componentCount),
                     tolerance, "univariate proportional boundary differs")) return false;
    if (!checkClose(static_cast<double>(boundaryActual[2]), 0.0, tolerance,
                    "univariate proportional boundary residual is not zero")) return false;
    return true;
}

template <typename Scalar>
bool testBivariateDefault(double tolerance) {
    // Non-contiguous, out-of-order trait and covariance positions.
    const Layout layout = bivariateLayout({5, 2}, {4, 0}, {3, 1});
    const double trait1Variance = 4.0, trait2Variance = 9.0;

    const REMLInitialization::Vector<Scalar> actual =
        initialize<Scalar>({}, {}, trait1Variance, trait2Variance, layout);
    if (!checkVector(actual,
                     oracleBivariateDefault<Scalar>(layout, trait1Variance, trait2Variance),
                     tolerance, "bivariate default differs")) return false;

    const double trait1Estimate = trait1Variance / layout.trait1.size();
    const double trait2Estimate = trait2Variance / layout.trait2.size();
    const double expectedCovariance =
        0.5 * std::sqrt(trait1Estimate * trait2Estimate);
    for (int pos : layout.covariance) {
        if (!checkClose(static_cast<double>(actual[pos]), expectedCovariance, tolerance,
                        "bivariate default covariance formula differs")) return false;
    }
    // 0.5 * sqrt(2 * 4.5) = 1.5, not sqrt(2 * 4.5) = 3.
    if (!checkDifferent(static_cast<double>(actual[layout.covariance[0]]),
                        std::sqrt(trait1Estimate * trait2Estimate), 0.5,
                        "bivariate default covariance is missing the 0.5 factor")) {
        return false;
    }
    // Trait positions are not covariance positions.
    if (!checkClose(static_cast<double>(actual[5]), trait1Estimate, tolerance,
                    "bivariate default trait 1 position differs")) return false;
    if (!checkClose(static_cast<double>(actual[0]), trait2Estimate, tolerance,
                    "bivariate default trait 2 position differs")) return false;
    return true;
}

template <typename Scalar>
bool testBivariateDefaultScalarPrecision() {
    // 2.06 / 3 and 4.86 / 3 are non-binary-exact per-component estimates whose
    // Scalar product rounds differently from a double-promoted product. This
    // fixture pins the legacy Scalar evaluation order instead of accepting a
    // one-ulp approximation.
    const Layout layout = bivariateLayout({6, 2, 4}, {7, 1, 5}, {0, 3});
    const double trait1Variance = 2.06, trait2Variance = 4.86;
    const REMLInitialization::Vector<Scalar> actual =
        initialize<Scalar>({}, {}, trait1Variance, trait2Variance, layout);
    const REMLInitialization::Vector<Scalar> expected =
        oracleBivariateDefault<Scalar>(layout, trait1Variance, trait2Variance);
    if (!checkVectorExact(actual, expected,
                          "bivariate default Scalar-evaluated covariance differs")) {
        return false;
    }

    if constexpr (std::is_same<Scalar, float>::value) {
        const Scalar trait1Estimate = actual[layout.trait1[0]];
        const Scalar trait2Estimate = actual[layout.trait2[0]];
        const auto scalarEvaluated = static_cast<Scalar>(
            0.5 * std::sqrt(trait1Estimate * trait2Estimate));
        const auto doubleEvaluated = static_cast<Scalar>(
            0.5 * std::sqrt(static_cast<double>(trait1Estimate) * static_cast<double>(trait2Estimate)));
        if (!check(doubleEvaluated != scalarEvaluated,
                   "fixture cannot distinguish Scalar and double covariance products")) {
            return false;
        }
        for (int pos : layout.covariance) {
            if (!check(actual[pos] == scalarEvaluated,
                       "bivariate default covariance is not the Scalar-evaluated value")) {
                return false;
            }
            if (!check(actual[pos] != doubleEvaluated,
                       "bivariate default covariance used the double-product shortcut")) {
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool testBivariateAbsolute(double tolerance) {
    const Layout layout = bivariateLayout({5, 2}, {4, 0}, {3, 1});
    const std::vector<double> priorVariances{0.1, 0.2, 0.3, 0.4, 0.5, 0.6};

    const REMLInitialization::Vector<Scalar> actual =
        initialize<Scalar>(priorVariances, {0.6, 0.5, 0.4, 0.3, 0.2, 0.1},
                           4.0, 9.0, layout);
    if (!checkVector(actual,
                     oracleBivariateAbsolute<Scalar>(priorVariances, layout.componentCount),
                     tolerance, "bivariate absolute differs")) return false;
    // Every position is copied, including both residuals and covariances.
    if (!checkClose(static_cast<double>(actual[2]), 0.3, tolerance,
                    "bivariate absolute trait 1 residual differs")) return false;
    if (!checkClose(static_cast<double>(actual[0]), 0.1, tolerance,
                    "bivariate absolute trait 2 residual differs")) return false;
    if (!checkClose(static_cast<double>(actual[3]), 0.4, tolerance,
                    "bivariate absolute covariance differs")) return false;
    return true;
}

template <typename Scalar>
bool testBivariateProportional(double tolerance) {
    // Non-contiguous, out-of-order trait and covariance positions.
    const Layout layout = bivariateLayout({5, 2}, {4, 0}, {3, 1});
    const double trait1Variance = 4.0, trait2Variance = 9.0;
    std::vector<double> proportions(6, 0.0);
    proportions[5] = 0.25; // trait 1 genetic
    proportions[2] = 0.9;  // trait 1 residual prior is ignored
    proportions[4] = 0.5;  // trait 2 genetic
    proportions[0] = 0.9;  // trait 2 residual prior is ignored
    proportions[3] = 0.1;  // covariance genetic
    proportions[1] = 0.2;  // covariance residual

    const REMLInitialization::Vector<Scalar> actual =
        initialize<Scalar>({}, proportions, trait1Variance, trait2Variance, layout);
    if (!checkVector(actual,
                     oracleBivariateProportional<Scalar>(layout, proportions, trait1Variance,
                                                         trait2Variance),
                     tolerance, "bivariate proportional differs")) return false;

    // Regression: trait 2 genetic positions use trait 1's variance
    // (0.5 * 4 = 2), not trait 2's variance (0.5 * 9 = 4.5).
    if (!checkClose(static_cast<double>(actual[4]), 0.5 * trait1Variance, tolerance,
                    "bivariate proportional trait 2 genetic value differs")) return false;
    if (!checkDifferent(static_cast<double>(actual[4]), 0.5 * trait2Variance, 1.0,
                        "bivariate proportional trait 2 genetic used trait 2 variance")) {
        return false;
    }
    // Regression: trait 2's residual uses trait 2's variance
    // ((1 - 0.5) * 9 = 4.5), not trait 1's variance ((1 - 0.5) * 4 = 2).
    if (!checkClose(static_cast<double>(actual[0]), 0.5 * trait2Variance, tolerance,
                    "bivariate proportional trait 2 residual value differs")) return false;
    if (!checkDifferent(static_cast<double>(actual[0]), 0.5 * trait1Variance, 1.0,
                        "bivariate proportional trait 2 residual used trait 1 variance")) {
        return false;
    }
    // Trait 1's residual uses trait 1's variance: (1 - 0.25) * 4 = 3.
    if (!checkClose(static_cast<double>(actual[2]), 0.75 * trait1Variance, tolerance,
                    "bivariate proportional trait 1 residual value differs")) return false;
    if (!checkDifferent(static_cast<double>(actual[2]), 0.9 * trait1Variance, 0.3,
                        "bivariate proportional used the residual position's prior")) {
        return false;
    }
    // Covariance proportions are placed at the covariance positions and scaled
    // by sqrt(4 * 9) = 6.
    if (!checkClose(static_cast<double>(actual[3]), 0.1 * 6.0, tolerance,
                    "bivariate proportional genetic covariance differs")) return false;
    if (!checkClose(static_cast<double>(actual[1]), 0.2 * 6.0, tolerance,
                    "bivariate proportional residual covariance differs")) return false;
    if (!checkDifferent(static_cast<double>(actual[3]), static_cast<double>(actual[1]), 0.3,
                        "bivariate proportional covariance placement is indistinguishable")) {
        return false;
    }

    // A bivariate layout without covariance components (legacy --reml-bivar-nocove)
    // still follows the bivariate proportional branch.
    const Layout noCovariance = bivariateLayout({0, 2}, {1, 3}, {});
    const std::vector<double> noCovarianceProportions{0.25, 0.5, 0.0, 0.0};
    const REMLInitialization::Vector<Scalar> noCovarianceActual =
        initialize<Scalar>({}, noCovarianceProportions, trait1Variance, trait2Variance,
                           noCovariance);
    if (!checkVector(noCovarianceActual,
                     oracleBivariateProportional<Scalar>(noCovariance,
                                                         noCovarianceProportions,
                                                         trait1Variance, trait2Variance),
                     tolerance, "bivariate proportional without covariance differs")) return false;

    // Two GRMs: both traits' genetic prior sums are exactly 1.0, so both
    // residuals are zero and must not fail. Trait 2's two genetic positions
    // still use trait 1's variance.
    const Layout multi = bivariateLayout({0, 3, 6}, {1, 4, 7}, {2, 5, 8});
    std::vector<double> multiProportions(9, 0.0);
    multiProportions[0] = 0.4;
    multiProportions[3] = 0.6;
    multiProportions[1] = 0.2;
    multiProportions[4] = 0.8;
    multiProportions[2] = 0.05;
    multiProportions[5] = 0.1;
    multiProportions[8] = 0.15;
    const REMLInitialization::Vector<Scalar> multiActual =
        initialize<Scalar>({}, multiProportions, trait1Variance, trait2Variance, multi);
    if (!checkVector(multiActual,
                     oracleBivariateProportional<Scalar>(multi, multiProportions,
                                                         trait1Variance, trait2Variance),
                     tolerance, "bivariate multi-GRM proportional differs")) return false;
    if (!checkClose(static_cast<double>(multiActual[6]), 0.0, tolerance,
                    "bivariate proportional trait 1 sum==1 boundary residual is not zero")) {
        return false;
    }
    if (!checkClose(static_cast<double>(multiActual[7]), 0.0, tolerance,
                    "bivariate proportional trait 2 sum==1 boundary residual is not zero")) {
        return false;
    }
    if (!checkClose(static_cast<double>(multiActual[1]), 0.2 * trait1Variance, tolerance,
                    "bivariate proportional first trait 2 genetic value differs")) return false;
    if (!checkClose(static_cast<double>(multiActual[4]), 0.8 * trait1Variance, tolerance,
                    "bivariate proportional second trait 2 genetic value differs")) return false;
    if (!checkDifferent(static_cast<double>(multiActual[4]), 0.8 * trait2Variance, 0.5,
                        "bivariate proportional multi-GRM trait 2 genetic used trait 2 variance")) {
        return false;
    }
    return true;
}

template <typename Scalar>
bool testEmptyVersusZeroPriors(double tolerance) {
    const double variance = 4.0;

    // Empty absolute and proportional priors select the default.
    const REMLInitialization::Vector<Scalar> defaulted =
        initialize<Scalar>({}, {}, variance, 0.0, univariateLayout(2));
    if (!checkVector(defaulted, oracleUnivariateDefault<Scalar>(variance, 2), tolerance,
                     "empty priors did not select the univariate default")) return false;

    // A non-empty proportional vector of zeros is not empty: genetic
    // components are zero and the residual absorbs the full variance.
    const REMLInitialization::Vector<Scalar> proportionalZeros =
        initialize<Scalar>({}, {0.0}, variance, 0.0, univariateLayout(2));
    if (!checkVector(proportionalZeros,
                     oracleUnivariateProportional<Scalar>(variance, {0.0}, 2), tolerance,
                     "zero proportional prior did not select the proportional branch")) {
        return false;
    }
    if (!checkClose(static_cast<double>(proportionalZeros[1]), variance, tolerance,
                    "zero proportional prior residual differs")) return false;

    // A non-empty full absolute vector of zeros sets every component to zero,
    // while a short absolute vector derives the residual.
    const REMLInitialization::Vector<Scalar> absoluteZeros =
        initialize<Scalar>({0.0, 0.0}, {}, variance, 0.0, univariateLayout(2));
    if (!checkVector(absoluteZeros, oracleUnivariateAbsolute<Scalar>(variance, {0.0, 0.0}, 2),
                     tolerance, "zero full absolute prior differs")) return false;
    if (!checkClose(static_cast<double>(absoluteZeros[1]), 0.0, tolerance,
                    "zero full absolute prior did not supply the residual")) return false;

    const REMLInitialization::Vector<Scalar> absoluteShortZeros =
        initialize<Scalar>({0.0}, {}, variance, 0.0, univariateLayout(2));
    if (!checkVector(absoluteShortZeros,
                     oracleUnivariateAbsolute<Scalar>(variance, {0.0}, 2), tolerance,
                     "zero short absolute prior differs")) return false;
    if (!checkClose(static_cast<double>(absoluteShortZeros[1]), variance, tolerance,
                    "zero short absolute prior did not derive the residual")) return false;

    // Non-empty absolute priors win even when they are all zero.
    const REMLInitialization::Vector<Scalar> absolutePriority =
        initialize<Scalar>({0.0, 0.0}, {0.5, 0.5}, variance, 0.0, univariateLayout(2));
    if (!checkVector(absolutePriority,
                     oracleUnivariateAbsolute<Scalar>(variance, {0.0, 0.0}, 2),
                     tolerance, "zero absolute prior did not precede proportional priors")) {
        return false;
    }

    // Bivariate: zero proportional priors zero the genetic components and use
    // each trait's own variance for its residual.
    const Layout layout = bivariateLayout({5, 2}, {4, 0}, {3, 1});
    const std::vector<double> zeros(6, 0.0);
    const REMLInitialization::Vector<Scalar> bivariateZeros =
        initialize<Scalar>({}, zeros, 4.0, 9.0, layout);
    if (!checkVector(bivariateZeros,
                     oracleBivariateProportional<Scalar>(layout, zeros, 4.0, 9.0),
                     tolerance, "bivariate zero proportional prior differs")) return false;
    if (!checkClose(static_cast<double>(bivariateZeros[2]), 4.0, tolerance,
                    "bivariate zero proportional trait 1 residual differs")) return false;
    if (!checkClose(static_cast<double>(bivariateZeros[0]), 9.0, tolerance,
                    "bivariate zero proportional trait 2 residual differs")) return false;

    // Bivariate zero absolute priors zero every position, including residuals.
    const REMLInitialization::Vector<Scalar> bivariateAbsoluteZeros =
        initialize<Scalar>(zeros, zeros, 4.0, 9.0, layout);
    if (!checkVector(bivariateAbsoluteZeros,
                     oracleBivariateAbsolute<Scalar>(zeros, layout.componentCount), tolerance,
                     "bivariate zero absolute prior differs")) return false;
    return true;
}

template <typename Scalar>
bool runAll(double tolerance) {
    return testUnivariateDefault<Scalar>(tolerance) &&
           testUnivariateAbsolute<Scalar>(tolerance) &&
           testUnivariateProportional<Scalar>(tolerance) &&
           testBivariateDefault<Scalar>(tolerance) &&
           testBivariateDefaultScalarPrecision<Scalar>() &&
           testBivariateAbsolute<Scalar>(tolerance) &&
           testBivariateProportional<Scalar>(tolerance) &&
           testEmptyVersusZeroPriors<Scalar>(tolerance);
}

} // namespace

int main() {
    bool passed = true;
    if (!runAll<float>(2e-4)) {
        std::cerr << "float REML initialization checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<double>(1e-11)) {
        std::cerr << "double REML initialization checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
