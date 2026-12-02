#include "analysis/LiabilityScale.h"

#include <boost/math/distributions/normal.hpp>

#include <cmath>
#include <iostream>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool expect_close(double actual, double expected, double abs_tolerance,
                  const char* message, double rel_tolerance = 0.0) {
    const double tolerance = abs_tolerance + rel_tolerance * std::abs(expected);
    if (std::isfinite(actual) && std::isfinite(expected) &&
        std::abs(actual - expected) <= tolerance) return true;
    std::cerr.precision(17);
    std::cerr << message << ": expected " << expected << ", got " << actual
              << ", tolerance " << tolerance << std::endl;
    return false;
}

// Literal transcription of the legacy four-update Newton quantile. The
// liability scale intentionally keeps this approximation, so the equality
// check below fails if normalQuantile is replaced by a Boost quantile.
double legacyNormalUpper(double x) {
    double z = 0.0;
    if (x > 0) z = -1.0 * x;
    else z = x;
    double sqrt2pi = 2.50662827463;
    double t0, z1, p0;
    t0 = 1 / (1 + 0.2316419 * std::fabs(z));
    z1 = std::exp(-0.5 * z * z) / sqrt2pi;
    p0 = z1 * t0 * (0.31938153 + t0 * (-0.356563782 + t0 * (1.781477937 + t0 * (-1.821255978 + 1.330274429 * t0))));
    return x >= 0 ? p0 : 1.0 - p0;
}

double legacyNormalDensity(double x) {
    return (0.39894228 * std::exp(-0.5 * std::pow(x, 2)));
}

double legacyQuantileStep(double x, double y) {
    return (y + 0.5 * x * std::pow(y, 2) + (2 * std::pow(x, 2) + 1) * std::pow(y, 3) / 6 + (6 * std::pow(x, 3) + 7 * x) * std::pow(y, 4) / 12);
}

double legacyNormalQuantile(double p, bool upper) {
    double x = 0;
    if (upper) p = 1 - p;
    for (int i = 0; i < 4; i++) x = x + legacyQuantileStep(x, (legacyNormalUpper(x) - p) / legacyNormalDensity(x));
    return (x);
}

int testNormalFunctions() {
    using boost::math::complement;
    const boost::math::normal normal(0.0, 1.0);
    for (double x : {-3.0, -2.0, -1.0, 0.0, 0.75, 3.0}) {
        const double exact_upper = 0.5 * std::erfc(x / std::sqrt(2.0));
        const double exact_density = std::exp(-0.5 * x * x) / std::sqrt(2.0 * std::acos(-1.0));
        if (!expect_close(LiabilityScale::normalUpper(x), exact_upper, 2e-7,
                          "normalUpper differs from std::erfc") ||
            !expect_close(LiabilityScale::normalDensity(x), exact_density, 1e-8,
                          "normalDensity differs from the normal density")) return 1;
    }
    if (!expect_close(LiabilityScale::normalQuantile(0.5), 0.0, 2e-8,
                      "normalQuantile median failed") ||
        !expect_close(LiabilityScale::normalQuantile(0.975, false),
                      boost::math::quantile(complement(normal, 0.975)), 2e-6,
                      "upper-tail normalQuantile negative quantile differs from Boost.Math") ||
        !expect_close(LiabilityScale::normalQuantile(0.025, false),
                      boost::math::quantile(complement(normal, 0.025)), 2e-6,
                      "upper-tail normalQuantile positive quantile differs from Boost.Math") ||
        !expect_close(LiabilityScale::normalQuantile(0.975, true),
                      boost::math::quantile(normal, 0.975), 2e-6,
                      "lower-tail normalQuantile positive quantile differs from Boost.Math") ||
        !expect_close(LiabilityScale::normalQuantile(0.025, true),
                      boost::math::quantile(normal, 0.025), 2e-6,
                      "lower-tail normalQuantile negative quantile differs from Boost.Math")) return 1;
    return 0;
}

int testLegacyArithmetic() {
    for (double x : {-3.0, -1.0, 0.0, 2.5}) {
        if (!expect_close(LiabilityScale::normalUpper(x), legacyNormalUpper(x), 0.0,
                          "normalUpper does not match the legacy approximation") ||
            !expect_close(LiabilityScale::normalDensity(x), legacyNormalDensity(x), 0.0,
                          "normalDensity does not match the legacy approximation")) return 1;
    }
    for (double p : {0.01, 0.025, 0.5, 0.9, 0.975, 0.99}) {
        for (bool upper : {true, false}) {
            if (!expect_close(LiabilityScale::normalQuantile(p, upper),
                              legacyNormalQuantile(p, upper), 0.0,
                              "normalQuantile does not match the legacy Newton arithmetic")) return 1;
        }
    }
    return 0;
}

int testTransformHeritability() {
    const boost::math::normal normal(0.0, 1.0);
    const double cases[][3] = {
        {0.5, 0.1, 0.5},
        {0.2, 0.05, 0.8},
        {0.3, 0.01, 0.4},
        {0.1, 0.2, 0.25},
        {0.5, 0.5, 0.6},
    };
    for (const auto& values : cases) {
        const double P = values[0];
        const double K = values[1];
        const double hsq = values[2];
        const double threshold = boost::math::quantile(normal, K);
        const double density = std::exp(-0.5 * threshold * threshold) /
                               std::sqrt(2.0 * std::acos(-1.0));
        const double factor = (K * (1.0 - K) / (density * density)) *
                              (K * (1.0 - K) / (P * (1.0 - P)));
        if (!expect_close(LiabilityScale::transformHeritability(P, K, hsq),
                          hsq * factor, 0.0,
                          "transformHeritability differs from the Boost.Math oracle",
                          1e-5)) return 1;
    }
    return 0;
}

} // namespace

int main() {
    if (int result = testNormalFunctions()) return result;
    if (int result = testLegacyArithmetic()) return result;
    if (int result = testTransformHeritability()) return result;
    return 0;
}
