#include "analysis/stat/LiabilityScale.h"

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
double legacy_normal_upper(double value) {
    double z_score = 0.0;
    if (value > 0) z_score = -1.0 * value;
    else z_score = value;
    double sqrt2pi = 2.50662827463;
    double t0, z1, p0;
    t0 = 1 / (1 + 0.2316419 * std::fabs(z_score));
    z1 = std::exp(-0.5 * z_score * z_score) / sqrt2pi;
    p0 = z1 * t0 * (0.31938153 + t0 * (-0.356563782 + t0 * (1.781477937 + t0 * (-1.821255978 + 1.330274429 * t0))));
    return value >= 0 ? p0 : 1.0 - p0;
}

double legacy_normal_density(double value) {
    return (0.39894228 * std::exp(-0.5 * std::pow(value, 2)));
}

double legacy_quantile_step(double estimate, double step) {
    return (step + 0.5 * estimate * std::pow(step, 2) + (2 * std::pow(estimate, 2) + 1) * std::pow(step, 3) / 6 + (6 * std::pow(estimate, 3) + 7 * estimate) * std::pow(step, 4) / 12);
}

double legacy_normal_quantile(double probability, bool upper) {
    double quantile = 0;
    if (upper) probability = 1 - probability;
    for (int i = 0; i < 4; i++) quantile = quantile + legacy_quantile_step(quantile, (legacy_normal_upper(quantile) - probability) / legacy_normal_density(quantile));
    return (quantile);
}

int test_normal_functions() {
    const boost::math::normal normal(0.0, 1.0);
    for (double value : {-3.0, -2.0, -1.0, 0.0, 0.75, 3.0}) {
        const double exact_upper = 0.5 * std::erfc(value / std::sqrt(2.0));
        const double exact_density = std::exp(-0.5 * value * value) / std::sqrt(2.0 * std::acos(-1.0));
        if (!expect_close(liability_scale::normal_upper(value), exact_upper, 2e-7,
                          "normalUpper differs from std::erfc") ||
            !expect_close(liability_scale::normal_density(value), exact_density, 1e-8,
                          "normalDensity differs from the normal density")) return 1;
    }
    if (!expect_close(liability_scale::normal_quantile(0.5), 0.0, 2e-8,
                      "normalQuantile median failed") ||
        !expect_close(liability_scale::normal_quantile(0.975, false),
                      boost::math::quantile(boost::math::complement(normal, 0.975)), 2e-6,
                      "upper-tail normalQuantile negative quantile differs from Boost.Math") ||
        !expect_close(liability_scale::normal_quantile(0.025, false),
                      boost::math::quantile(boost::math::complement(normal, 0.025)), 2e-6,
                      "upper-tail normalQuantile positive quantile differs from Boost.Math") ||
        !expect_close(liability_scale::normal_quantile(0.975, true),
                      boost::math::quantile(normal, 0.975), 2e-6,
                      "lower-tail normalQuantile positive quantile differs from Boost.Math") ||
        !expect_close(liability_scale::normal_quantile(0.025, true),
                      boost::math::quantile(normal, 0.025), 2e-6,
                      "lower-tail normalQuantile negative quantile differs from Boost.Math")) return 1;
    return 0;
}

int test_legacy_arithmetic() {
    for (double value : {-3.0, -1.0, 0.0, 2.5}) {
        if (!expect_close(liability_scale::normal_upper(value), legacy_normal_upper(value), 0.0,
                          "normalUpper does not match the legacy approximation") ||
            !expect_close(liability_scale::normal_density(value), legacy_normal_density(value), 0.0,
                          "normalDensity does not match the legacy approximation")) return 1;
    }
    for (double probability : {0.01, 0.025, 0.5, 0.9, 0.975, 0.99}) {
        for (bool upper : {true, false}) {
            if (!expect_close(liability_scale::normal_quantile(probability, upper),
                              legacy_normal_quantile(probability, upper), 0.0,
                              "normalQuantile does not match the legacy Newton arithmetic")) return 1;
        }
    }
    return 0;
}

int test_transform_heritability() {
    const boost::math::normal normal(0.0, 1.0);
    const double cases[][3] = {
        {0.5, 0.1, 0.5},
        {0.2, 0.05, 0.8},
        {0.3, 0.01, 0.4},
        {0.1, 0.2, 0.25},
        {0.5, 0.5, 0.6},
    };
    for (const auto& values : cases) {
        const double case_proportion = values[0];
        const double population_prevalence = values[1];
        const double hsq = values[2];
        const double threshold = boost::math::quantile(normal, population_prevalence);
        const double density = std::exp(-0.5 * threshold * threshold) /
                               std::sqrt(2.0 * std::acos(-1.0));
        const double factor = (population_prevalence * (1.0 - population_prevalence) / (density * density)) *
                              (population_prevalence * (1.0 - population_prevalence) / (case_proportion * (1.0 - case_proportion)));
        if (!expect_close(liability_scale::transform_heritability(case_proportion, population_prevalence, hsq),
                          hsq * factor, 0.0,
                          "transformHeritability differs from the Boost.Math oracle",
                          1e-5)) return 1;
    }
    return 0;
}

} // namespace

int main() {
    if (int result = test_normal_functions()) return result;
    if (int result = test_legacy_arithmetic()) return result;
    if (int result = test_transform_heritability()) return result;
    return 0;
}
