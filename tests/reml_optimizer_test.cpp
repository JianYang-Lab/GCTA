#include "analysis/REMLOptimizer.h"

#include <Eigen/Dense>

#include <cmath>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <type_traits>

namespace {

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template<typename Scalar>
using Vector = REMLOptimizer::Vector<Scalar>;

template<typename Scalar>
Vector<Scalar> makeVector(std::initializer_list<double> values) {
    Vector<Scalar> result(static_cast<int>(values.size()));
    int index = 0;
    for(double value : values) result[index++] = static_cast<Scalar>(value);
    return result;
}

// Independent restatement of the relative squared norm, used to establish the
// threshold fixture values without calling the module under test.
template<typename Scalar>
Scalar relativeSquaredNorm(const Vector<Scalar> &current, const Vector<Scalar> &previous) {
    Scalar squaredDifference = static_cast<Scalar>(0);
    Scalar squaredCurrent = static_cast<Scalar>(0);
    for(int i = 0; i < current.size(); i++) {
        const Scalar difference = current[i] - previous[i];
        squaredDifference += difference * difference;
        squaredCurrent += current[i] * current[i];
    }
    return squaredDifference / squaredCurrent;
}

template<typename Scalar>
bool expectConverged(const Vector<Scalar> &current, const Vector<Scalar> &previous,
                     double dlogL, bool expected, const char *label) {
    const bool actual = REMLOptimizer::hasConverged(current, previous, dlogL);
    if(actual == expected) return true;
    std::cerr << label << ": expected " << (expected ? "true" : "false")
              << " but got " << (actual ? "true" : "false") << " for dlogL=" << dlogL
              << std::endl;
    return false;
}

struct LikelihoodCase {
    double logdetCovariates;
    double logdetVariance;
    double projectedPhenotype;
    double expected;
    const char *label;
};

bool testRestrictedLogLikelihood() {
    // Each expected value is the hand-computed restricted log likelihood
    // -0.5 * (logdetCovariates + logdetVariance + projectedPhenotype).
    const LikelihoodCase cases[] = {
        {1.5, 2.25, -4.0, 0.125, "direct known value"},
        {-3.5, 0.75, 2.25, 0.25, "negative logdetCovariates"},
        {1e16, -1e16, 1.0, -0.5, "left-to-right addition order"},
    };
    for(const LikelihoodCase &testCase : cases) {
        const double actual = REMLOptimizer::restrictedLogLikelihood(
            testCase.logdetCovariates, testCase.logdetVariance,
            testCase.projectedPhenotype);
        if(!check(actual == testCase.expected, testCase.label)) {
            std::cerr << "  inputs: " << testCase.logdetCovariates << ", "
                      << testCase.logdetVariance << ", "
                      << testCase.projectedPhenotype << "; actual " << actual
                      << ", expected " << testCase.expected << std::endl;
            return false;
        }
    }
    return true;
}

bool testNonnegativeLikelihoodRatio() {
    double ratio = REMLOptimizer::nonnegativeLikelihoodRatio(-100.0, -102.5);
    if(!check(ratio == 5.0, "positive likelihood ratio differs")) return false;

    // Reversing the subtraction would give -5 and clamp to zero here.
    ratio = REMLOptimizer::nonnegativeLikelihoodRatio(-100.0, -95.0);
    if(!check(ratio == 0.0 && !std::signbit(ratio), "negative likelihood ratio was not clamped")) {
        return false;
    }

    ratio = REMLOptimizer::nonnegativeLikelihoodRatio(-100.0, -100.0);
    if(!check(ratio == 0.0 && !std::signbit(ratio), "equal likelihoods did not give positive zero")) {
        return false;
    }

    // An exact signed-zero difference is not negative, so it must survive the
    // clamp as negative zero rather than being replaced by +0.
    ratio = REMLOptimizer::nonnegativeLikelihoodRatio(-0.0, 0.0);
    if(!check(ratio == 0.0 && std::signbit(ratio), "signed-zero likelihood ratio was not preserved")) {
        return false;
    }
    return true;
}

template<typename Scalar>
bool testConvergenceRelativeThreshold() {
    const Vector<Scalar> current = makeVector<Scalar>({0.0, 1.0});
    const Vector<Scalar> equal = makeVector<Scalar>({1e-4, 1.0});
    const Vector<Scalar> below = makeVector<Scalar>(
        {static_cast<double>(std::nextafter(static_cast<Scalar>(1e-4),
                                            static_cast<Scalar>(0))), 1.0});
    const Vector<Scalar> above = makeVector<Scalar>(
        {static_cast<double>(std::nextafter(
            static_cast<Scalar>(1e-4), std::numeric_limits<Scalar>::infinity())), 1.0});

    const Scalar equalRatio = relativeSquaredNorm(current, equal);
    if constexpr(std::is_same<Scalar, double>::value) {
        // The difference is exactly 1e-4 and the current norm is 1, so the
        // manual relative squared norm is exactly 1e-8.
        if(!check(equalRatio == 1e-8, "double relative norm is not exactly 1e-8")) return false;
    } else {
        // float(1e-4)^2 is below the double threshold; exact equality is only
        // representable in the double case.
        if(!check(static_cast<double>(equalRatio) < 1e-8,
                  "float relative norm is not below 1e-8")) return false;
    }
    if(!check(relativeSquaredNorm(current, below) < 1e-8,
              "relative norm just below 1e-8 is not below threshold")) return false;
    if(!check(relativeSquaredNorm(current, above) > 1e-8,
              "relative norm just above 1e-8 is not above threshold")) return false;

    if constexpr(std::is_same<Scalar, double>::value) {
        if(!expectConverged(current, equal, 0.0, false,
                            "relative norm equal to 1e-8 must not converge")) return false;
    } else {
        if(!expectConverged(current, equal, 0.0, true,
                            "float relative norm below 1e-8 must converge")) return false;
    }
    if(!expectConverged(current, below, 0.0, true,
                        "relative norm below 1e-8 must converge")) return false;
    if(!expectConverged(current, above, 0.0, false,
                        "relative norm above 1e-8 must not converge")) return false;
    return true;
}

template<typename Scalar>
bool testConvergenceLikelihoodThresholds() {
    const Vector<Scalar> current = makeVector<Scalar>({0.25, -0.5, 0.75});
    const Vector<Scalar> previous = current;
    if(!check(relativeSquaredNorm(current, previous) == static_cast<Scalar>(0),
              "stable fixture has a nonzero relative norm")) return false;

    const double below1e4 = std::nextafter(1e-4, 0.0);
    const double above1e4 = std::nextafter(1e-4, std::numeric_limits<double>::infinity());
    const double below1e2 = std::nextafter(1e-2, 0.0);
    const double above1e2 = std::nextafter(1e-2, std::numeric_limits<double>::infinity());

    if(!expectConverged(current, previous, 0.0, true,
                        "zero log-likelihood change must converge")) return false;
    if(!expectConverged(current, previous, below1e4, true,
                        "positive dlogL just below 1e-4 must converge")) return false;
    if(!expectConverged(current, previous, 1e-4, false,
                        "positive dlogL equal to 1e-4 must not converge")) return false;
    if(!expectConverged(current, previous, above1e4, false,
                        "positive dlogL just above 1e-4 must not converge")) return false;
    if(!expectConverged(current, previous, -below1e4, true,
                        "negative dlogL just below 1e-4 must converge")) return false;
    if(!expectConverged(current, previous, -1e-4, true,
                        "negative dlogL equal to 1e-4 must converge")) return false;
    if(!expectConverged(current, previous, -above1e4, true,
                        "negative dlogL just above 1e-4 must converge")) return false;

    if(!expectConverged(current, previous, 1e-3, false,
                        "positive intermediate dlogL must not converge")) return false;
    if(!expectConverged(current, previous, -1e-3, true,
                        "negative intermediate dlogL must converge")) return false;

    if(!expectConverged(current, previous, below1e2, false,
                        "positive dlogL just below 1e-2 must not converge")) return false;
    if(!expectConverged(current, previous, -below1e2, true,
                        "negative dlogL just below 1e-2 must converge")) return false;
    if(!expectConverged(current, previous, 1e-2, false,
                        "positive dlogL equal to 1e-2 must not converge")) return false;
    if(!expectConverged(current, previous, -1e-2, false,
                        "negative dlogL equal to 1e-2 must not converge")) return false;
    if(!expectConverged(current, previous, above1e2, false,
                        "positive dlogL just above 1e-2 must not converge")) return false;
    if(!expectConverged(current, previous, -above1e2, false,
                        "negative dlogL just above 1e-2 must not converge")) return false;
    return true;
}

template<typename Scalar>
bool testConvergenceRequiresBothConditions() {
    const Vector<Scalar> current = makeVector<Scalar>({0.0, 1.0});
    const Vector<Scalar> moved = makeVector<Scalar>(
        {static_cast<double>(std::nextafter(
            static_cast<Scalar>(1e-4), std::numeric_limits<Scalar>::infinity())), 1.0});
    const Vector<Scalar> stable = current;

    if(!check(relativeSquaredNorm(current, moved) > 1e-8,
              "moved fixture is not above the relative threshold")) return false;
    if(!expectConverged(current, moved, 0.0, false,
                        "relative change above 1e-8 must prevent convergence")) return false;
    if(!expectConverged(current, moved, -1e-3, false,
                        "relative change above 1e-8 must prevent convergence despite dlogL")) {
        return false;
    }
    if(!expectConverged(current, stable, 1e-3, false,
                        "likelihood change above 1e-4 must prevent convergence")) return false;
    return true;
}

template<typename Scalar>
bool runAll() {
    return testConvergenceRelativeThreshold<Scalar>() &&
        testConvergenceLikelihoodThresholds<Scalar>() &&
        testConvergenceRequiresBothConditions<Scalar>();
}

}

int main() {
    bool passed = true;
    if(!testRestrictedLogLikelihood()) {
        std::cerr << "restricted log likelihood checks failed" << std::endl;
        passed = false;
    }
    if(!testNonnegativeLikelihoodRatio()) {
        std::cerr << "likelihood ratio checks failed" << std::endl;
        passed = false;
    }
    if(!runAll<float>()) {
        std::cerr << "float convergence checks failed" << std::endl;
        passed = false;
    }
    if(!runAll<double>()) {
        std::cerr << "double convergence checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
