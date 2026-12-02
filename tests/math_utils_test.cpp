#include "analysis/stat/Distributions.h"
#include "analysis/stat/LiabilityScale.h"
#include "analysis/stat/StatLib.h"

#include "infra/CommFunc.h"
#include "infra/utils.hpp"

#include <Eigen/Dense>

#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/students_t.hpp>
#include <boost/math/special_functions/beta.hpp>

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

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
    std::cerr << std::setprecision(17) << message << ": expected " << expected
              << ", got " << actual << ", tolerance " << tolerance << std::endl;
    return false;
}

int test_string_utils() {
    std::vector<std::string> fields{"stale"};
    const std::string text = "  alpha,beta;;gamma\t delta \n";
    if (!check(split_legacy_string(text, fields) == 4, "split_legacy_string returned the wrong field count") ||
        !check(fields == std::vector<std::string>({"alpha", "beta", "gamma", "delta"}),
               "split_legacy_string did not split and trim fields correctly")) return 1;
    if (!check(split_legacy_string("one::two|three", fields, ":|") == 3,
               "split_legacy_string custom separators failed") ||
        !check(fields == std::vector<std::string>({"one", "two", "three"}),
               "split_legacy_string custom separator fields differ")) return 1;
    fields.clear();
    if (!check(split_legacy_string("", fields) == 0 && fields.empty(),
               "split_legacy_string empty input failed")) return 1;
    if (!check(split_legacy_string(" ,;\t", fields) == 0 && fields.empty(),
               "split_legacy_string separator-only input failed")) return 1;

    if (!check(first_legacy_string("alpha.beta.gamma", '.') == "alpha",
               "first_legacy_string did not return the first field") ||
        !check(first_legacy_string("alpha", '.').empty(),
               "first_legacy_string without a separator should be empty") ||
        !check(last_legacy_string("alpha.beta.gamma", '.') == "gamma",
               "last_legacy_string did not return the last field") ||
        !check(last_legacy_string("alpha.beta.", '.').empty(),
               "last_legacy_string with a trailing separator should be empty") ||
        !check(last_legacy_string("alpha", '.').empty(),
               "last_legacy_string without a separator should be empty")) return 1;

    std::string mixed = "AbC-xYz 019";
    uppercase_legacy(mixed);
    if (!check(mixed == "ABC-XYZ 019", "uppercase_legacy changed ASCII text incorrectly")) return 1;
    lowercase_legacy(mixed);
    if (!check(mixed == "abc-xyz 019", "lowercase_legacy changed ASCII text incorrectly")) return 1;
    if (!check(legacy_sub_string("zero one  two", 2) == "two",
               "legacy_sub_string returned the wrong token")) return 1;

    std::vector<int> matches{99};
    match_legacy_ids({"b", "missing", "a", "c"}, {"a", "b", "b"}, matches);
    if (!check(matches == std::vector<int>({1, -9, 0, -9}),
               "match_legacy_ids returned incorrect indices or missing markers")) return 1;
    return 0;
}

int test_common_utils() {
    if (!check(CommFunc::Abs(-3.5) == 3.5 && CommFunc::Abs(3.5) == 3.5 && CommFunc::Abs(0.0) == 0.0,
               "Abs failed")) return 1;
    if (!check(CommFunc::sum({}) == 0.0, "sum of an empty vector should be zero") ||
        !expect_close(CommFunc::sum({1.5, -2.0, 4.25}), 3.75, 0.0, "sum returned the wrong value") ||
        !expect_close(CommFunc::mean({1.5, -2.0, 4.25}), 1.25, 1e-15, "mean returned the wrong value")) return 1;

    const std::vector<double> odd{9.0, 1.0, 5.0};
    const auto odd_copy = odd;
    if (!check(CommFunc::median(odd) == 5.0, "odd-sized median failed") ||
        !check(odd == odd_copy, "median modified its input") ||
        !check(CommFunc::median({9.0, 1.0, 5.0, 3.0}) == 4.0, "even-sized median failed") ||
        !check(CommFunc::median({-2.5}) == -2.5, "single-element median failed")) return 1;

    const std::vector<double> sorted{0.0, 10.0, 20.0, 30.0};
    if (!expect_close(CommFunc::quantile(sorted, 0.0), 0.0, 0.0, "minimum quantile failed") ||
        !expect_close(CommFunc::quantile(sorted, 0.25), 7.5, 1e-15, "first-quartile interpolation failed") ||
        !expect_close(CommFunc::quantile(sorted, 0.5), 15.0, 1e-15, "median quantile interpolation failed") ||
        !expect_close(CommFunc::quantile(sorted, 1.0), 30.0, 0.0, "maximum quantile failed")) return 1;
    Eigen::VectorXd eigen_values(4);
    eigen_values << 0.0, 10.0, 20.0, 30.0;
    if (!expect_close(CommFunc::quantile(eigen_values, 0.4), 12.0, 1e-14,
                      "Eigen quantile interpolation failed")) return 1;
    const std::vector<double> empty;
    Eigen::VectorXd empty_eigen(0);
    if (!check(std::isnan(CommFunc::quantile(empty, 0.5)), "empty vector quantile should be NaN") ||
        !check(std::isnan(CommFunc::quantile(empty_eigen, 0.5)), "empty Eigen quantile should be NaN")) return 1;

    const std::vector<double> valuesX{1.0, 2.0, 4.0};
    const std::vector<double> valuesY{2.0, 1.0, 5.0};
    if (!expect_close(CommFunc::var(valuesX), 7.0 / 3.0, 2e-15, "sample variance failed") ||
        !expect_close(CommFunc::cov(valuesX, valuesY), 8.0 / 3.0, 2e-15, "sample covariance failed") ||
        !check(CommFunc::var({}) == 0.0 && CommFunc::var({4.0}) == 0.0,
               "degenerate sample variance should be zero")) return 1;

    constexpr double eps = std::numeric_limits<double>::epsilon();
    if (!check(CommFunc::FloatEqual(1.25, 1.25), "FloatEqual rejected exact equality") ||
        !check(CommFunc::FloatEqual(0.0, 0.5 * eps), "FloatEqual rejected a sub-epsilon difference") ||
        !check(!CommFunc::FloatEqual(0.0, eps), "FloatEqual accepted the epsilon boundary") ||
        !check(CommFunc::FloatNotEqual(0.0, eps), "FloatNotEqual rejected the epsilon boundary") ||
        !check(!CommFunc::FloatNotEqual(0.0, 0.5 * eps), "FloatNotEqual accepted a sub-epsilon difference")) return 1;
    if (!check(CommFunc::Sqr(-3.0) == 9.0, "Sqr failed") ||
        !check(CommFunc::Max(-2.0, 3.0) == 3.0 && CommFunc::Max(4.0, 3.0) == 4.0, "Max failed") ||
        !check(CommFunc::Min(-2.0, 3.0) == -2.0 && CommFunc::Min(4.0, 3.0) == 3.0, "Min failed") ||
        !check(CommFunc::Sign(-3.0, 2.0) == 3.0 && CommFunc::Sign(3.0, -2.0) == -3.0 &&
                   CommFunc::Sign(-3.0, 0.0) == 3.0,
               "Sign failed")) return 1;
    return 0;
}

int test_beta_gamma_distributions() {
    const double alpha = 2.5;
    const double beta = 3.5;
    for (double value : {0.0, 0.2, 0.8, 1.0}) {
        if (!expect_close(Distributions::incompleteBeta(alpha, beta, value), boost::math::ibeta(alpha, beta, value), 3e-8,
                          "incompleteBeta differs from Boost.Math", 3e-8)) return 1;
    }

    const boost::math::students_t students_t(7.0);
    if (!expect_close(Distributions::studentT(7.0, 0.0, true), 1.0, 0.0, "two-sided t probability at zero failed") ||
        !expect_close(Distributions::studentT(7.0, 0.0, false), 0.5, 0.0, "one-sided t probability at zero failed") ||
        !expect_close(Distributions::studentT(7.0, 1.75, true),
                      2.0 * boost::math::cdf(boost::math::complement(students_t, 1.75)), 3e-8,
                      "two-sided t probability differs from Boost.Math", 3e-8) ||
        !expect_close(Distributions::studentT(7.0, 1.75, false),
                      boost::math::cdf(boost::math::complement(students_t, 1.75)), 3e-8,
                      "one-sided t probability differs from Boost.Math", 3e-8)) return 1;

    const boost::math::chi_squared chi_squared(4.0);
    for (double value : {0.0, 3.7, 12.0}) {
        if (!expect_close(Distributions::chiSquareUpper(4.0, value), boost::math::cdf(boost::math::complement(chi_squared, value)),
                          3e-8, "chi-square upper tail differs from Boost.Math", 3e-8)) return 1;
    }
    return 0;
}

int test_inverse_distributions() {
    const boost::math::chi_squared chi_squared(4.0);
    if (!expect_close(Distributions::chiSquareQuantile(0.05, 4.0),
                      boost::math::quantile(boost::math::complement(chi_squared, 0.05)),
                      2e-5, "chiSquareQuantile differs from the Boost.Math upper-tail quantile")) return 1;
    return 0;
}

int test_fdr_and_interpolation() {
    const std::vector<double> adjusted = Distributions::benjaminiHochberg({0.04, 0.001, 0.02, 0.9});
    const std::vector<double> expected{0.04 * 4.0 / 3.0, 0.004, 0.04, 0.9};
    if (!check(adjusted.size() == expected.size(), "benjaminiHochberg returned the wrong size")) return 1;
    for (std::size_t i = 0; i < expected.size(); i++) {
        if (!expect_close(adjusted[i], expected[i], 1e-15, "benjaminiHochberg returned an incorrect q-value")) return 1;
    }
    if (!check(Distributions::benjaminiHochberg({}).empty(), "benjaminiHochberg empty input failed")) return 1;
    return 0;
}

int test_normal_and_chisq_distributions() {
    const boost::math::normal normal(0.0, 1.0);
    for (double value : {-2.0, -1.0, 0.0, 0.75, 3.0}) {
        const double exact_upper = 0.5 * std::erfc(value / std::sqrt(2.0));
        const double exact_density = std::exp(-0.5 * value * value) / std::sqrt(2.0 * std::acos(-1.0));
        if (!expect_close(LiabilityScale::normalUpper(value), exact_upper, 2e-7, "normalUpper differs from std::erfc") ||
            !expect_close(LiabilityScale::normalDensity(value), exact_density, 1e-8, "normalDensity differs from the normal density")) return 1;
    }
    if (!expect_close(LiabilityScale::normalQuantile(0.5), 0.0, 2e-8, "normalQuantile median failed") ||
        !expect_close(LiabilityScale::normalQuantile(0.975, false), boost::math::quantile(boost::math::complement(normal, 0.975)),
                      2e-6, "upper-tail normalQuantile differs from Boost.Math") ||
        !expect_close(LiabilityScale::normalQuantile(0.975, true), boost::math::quantile(normal, 0.975),
                      2e-6, "default lower-tail normalQuantile differs from Boost.Math") ||
        !expect_close(LiabilityScale::normalQuantile(0.025, true), boost::math::quantile(normal, 0.025),
                      2e-6, "default lower-tail normalQuantile negative quantile differs from Boost.Math")) return 1;

    const boost::math::chi_squared chi_squared(4.0);
    if (!check(Distributions::chiSquareUpperSentinel(-1.0, 4.0) == -9.0, "pchisq negative-input sentinel failed") ||
        !expect_close(Distributions::chiSquareUpperSentinel(0.0, 4.0), 1.0, 1e-14, "pchisq at zero failed") ||
        !expect_close(Distributions::chiSquareUpperSentinel(5.0, 4.0), boost::math::cdf(boost::math::complement(chi_squared, 5.0)),
                      2e-12, "pchisq differs from Boost.Math") ||
        !check(Distributions::chiSquareQuantile(-0.01, 4.0) == -9.0, "qchisq negative-input sentinel failed") ||
        !check(Distributions::chiSquareQuantile(1.0, 4.0) == 0.0, "qchisq at one should be zero") ||
        !expect_close(Distributions::chiSquareQuantile(0.05, 4.0), boost::math::quantile(boost::math::complement(chi_squared, 0.05)),
                      3e-9, "qchisq differs from Boost.Math")) return 1;
    const double infinity = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const boost::math::chi_squared fractional_df(2.5);
    if (!check(Distributions::chiSquareUpperSentinel(infinity, 4.0) == 0.0, "pchisq infinite-input behavior failed") ||
        !check(Distributions::chiSquareUpperSentinel(1.0, 0.0) == -9.0, "pchisq invalid-df sentinel failed") ||
        !check(std::isnan(Distributions::chiSquareUpperSentinel(nan, 4.0)), "pchisq NaN input was not propagated") ||
        !check(std::isnan(StatLib::pchisq(-1.0, 4)) || !std::isnan(StatLib::pchisq(infinity, 4.0)),
               "StatLib invalid-input behavior failed") ||
        !expect_close(StatLib::pchisq(5.0, 4), boost::math::cdf(boost::math::complement(chi_squared, 5.0)),
                      2e-12, "StatLib integer-df overload differs") ||
        !expect_close(StatLib::pchisq(5.0, 4.0), boost::math::cdf(boost::math::complement(chi_squared, 5.0)),
                      2e-12, "StatLib floating-df overload differs") ||
        !expect_close(Distributions::chiSquareUpperSentinel(5.0, 2.5), boost::math::cdf(boost::math::complement(fractional_df, 5.0)),
                      2e-12, "pchisq fractional-df result differs")) return 1;
    const boost::math::chi_squared chi_squared_one(1.0);
    if (!check(Distributions::chiSquareQuantile(0.0, 1.0) == -9.0, "qchisq zero-input sentinel failed") ||
        !check(Distributions::chiSquareQuantile(infinity, 1.0) == 0.0, "qchisq infinite-input behavior failed") ||
        !check(Distributions::chiSquareQuantile(nan, 1.0) == -9.0, "qchisq NaN-input sentinel failed") ||
        !check(std::isinf(StatLib::qchisqd1(0.0)) || !std::isnan(StatLib::qchisqd1(infinity)),
               "StatLib qchisqd1 boundary behavior failed") ||
        !expect_close(Distributions::chiSquareQuantile(0.05, 1.0), boost::math::quantile(boost::math::complement(chi_squared_one, 0.05)),
                      2e-8, "qchisq df-one delegation differs") ||
        !expect_close(Distributions::chiSquareQuantile(0.05, 2.5), boost::math::quantile(boost::math::complement(fractional_df, 0.05)),
                      3e-9, "qchisq fractional-df result differs")) return 1;
    return 0;
}

int test_weighted_chisq_and_vectors() {
    Eigen::VectorXd zero_weights = Eigen::VectorXd::Zero(2);
    if (!check(Distributions::weightedChiSquareUpper(1.0, zero_weights) == 2.0,
               "pchisqsum zero-weight sentinel failed")) return 1;

    Eigen::VectorXd unit_weights = Eigen::VectorXd::Ones(2);
    if (!expect_close(Distributions::weightedChiSquareUpper(2.0, unit_weights), std::exp(-1.0), 2e-10,
                      "weighted chi-square mean fallback should equal the chi-square two tail") ||
        !expect_close(Distributions::weightedChiSquareUpper(4.0, unit_weights), std::exp(-2.0), 2e-3,
                      "weighted chi-sum tail is not close to the exact chi-square two tail")) return 1;
    return 0;
}

} // namespace

int main() {
    if (int result = test_string_utils()) return result;
    if (int result = test_common_utils()) return result;
    if (int result = test_beta_gamma_distributions()) return result;
    if (int result = test_inverse_distributions()) return result;
    if (int result = test_fdr_and_interpolation()) return result;
    if (int result = test_normal_and_chisq_distributions()) return result;
    if (int result = test_weighted_chisq_and_vectors()) return result;
    return 0;
}
