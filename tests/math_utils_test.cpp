#include "analysis/stat/Distributions.h"
#include "analysis/stat/LiabilityScale.h"
#include "analysis/stat/StatLib.h"

#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/students_t.hpp>
#include <boost/math/special_functions/beta.hpp>

#include <algorithm>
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
    if (!check(split_fields(text, fields) == 4, "splitFields returned the wrong field count") ||
        !check(fields == std::vector<std::string>({"alpha", "beta", "gamma", "delta"}),
               "splitFields did not split and trim fields correctly")) return 1;
    if (!check(split_fields("one::two|three", fields, ":|") == 3,
               "splitFields custom separators failed") ||
        !check(fields == std::vector<std::string>({"one", "two", "three"}),
               "splitFields custom separator fields differ")) return 1;
    fields.clear();
    if (!check(split_fields("", fields) == 0 && fields.empty(),
               "splitFields empty input failed")) return 1;
    if (!check(split_fields(" ,;\t", fields) == 0 && fields.empty(),
               "splitFields separator-only input failed")) return 1;

    if (!check(before_first("alpha.beta.gamma", '.') == "alpha",
               "beforeFirst did not return the first field") ||
        !check(before_first("alpha", '.').empty(),
               "beforeFirst without a separator should be empty") ||
        !check(after_last("alpha.beta.gamma", '.') == "gamma",
               "afterLast did not return the last field") ||
        !check(after_last("alpha.beta.", '.').empty(),
               "afterLast with a trailing separator should be empty") ||
        !check(after_last("alpha", '.').empty(),
               "afterLast without a separator should be empty")) return 1;

    std::string mixed = "AbC-xYz 019";
    to_upper(mixed);
    if (!check(mixed == "ABC-XYZ 019", "toUpper changed ASCII text incorrectly")) return 1;
    to_lower(mixed);
    if (!check(mixed == "abc-xyz 019", "toLower changed ASCII text incorrectly")) return 1;
    if (!check(field_at("zero one  two", 2) == "two",
               "fieldAt returned the wrong token")) return 1;

    std::vector<int> matches{99};
    lookup_indices({"b", "missing", "a", "c"}, {"a", "b", "b"}, matches);
    if (!check(matches == std::vector<int>({1, -9, 0, -9}),
               "lookupIndices returned incorrect indices or missing markers")) return 1;
    return 0;
}

int test_common_utils() {
    if (!check(std::fabs(-3.5) == 3.5 && std::fabs(3.5) == 3.5 && std::fabs(0.0) == 0.0,
               "Abs failed")) return 1;
    if (!expect_close(stat_lib::mean({1.5, -2.0, 4.25}), 1.25, 1e-15, "mean returned the wrong value")) return 1;

    const std::vector<double> odd{9.0, 1.0, 5.0};
    const auto odd_copy = odd;
    if (!check(stat_lib::median(odd) == 5.0, "odd-sized median failed") ||
        !check(odd == odd_copy, "median modified its input") ||
        !check(stat_lib::median({9.0, 1.0, 5.0, 3.0}) == 4.0, "even-sized median failed") ||
        !check(stat_lib::median({-2.5}) == -2.5, "single-element median failed")) return 1;

    const std::vector<double> sorted{0.0, 10.0, 20.0, 30.0};
    if (!expect_close(stat_lib::quantile(sorted, 0.0), 0.0, 0.0, "minimum quantile failed") ||
        !expect_close(stat_lib::quantile(sorted, 0.25), 7.5, 1e-15, "first-quartile interpolation failed") ||
        !expect_close(stat_lib::quantile(sorted, 0.5), 15.0, 1e-15, "median quantile interpolation failed") ||
        !expect_close(stat_lib::quantile(sorted, 1.0), 30.0, 0.0, "maximum quantile failed")) return 1;
    Eigen::VectorXd eigen_values(4);
    eigen_values << 0.0, 10.0, 20.0, 30.0;
    if (!expect_close(stat_lib::quantile(eigen_values, 0.4), 12.0, 1e-14,
                      "Eigen quantile interpolation failed")) return 1;
    const std::vector<double> empty;
    Eigen::VectorXd empty_eigen(0);
    if (!check(std::isnan(stat_lib::quantile(empty, 0.5)), "empty vector quantile should be NaN") ||
        !check(std::isnan(stat_lib::quantile(empty_eigen, 0.5)), "empty Eigen quantile should be NaN")) return 1;

    const std::vector<double> values_x{1.0, 2.0, 4.0};
    const std::vector<double> values_y{2.0, 1.0, 5.0};
    if (!expect_close(stat_lib::var(values_x), 7.0 / 3.0, 2e-15, "sample variance failed") ||
        !expect_close(stat_lib::cov(values_x, values_y), 8.0 / 3.0, 2e-15, "sample covariance failed") ||
        !check(stat_lib::var({}) == 0.0 && stat_lib::var({4.0}) == 0.0,
               "degenerate sample variance should be zero")) return 1;

    constexpr double EPS = std::numeric_limits<double>::epsilon();
    if (!check(stat_lib::nearly_equal(1.25, 1.25), "FloatEqual rejected exact equality") ||
        !check(stat_lib::nearly_equal(0.0, 0.5 * EPS), "FloatEqual rejected a sub-epsilon difference") ||
        !check(!stat_lib::nearly_equal(0.0, EPS), "FloatEqual accepted the epsilon boundary") ||
        !check(stat_lib::nearly_not_equal(0.0, EPS), "FloatNotEqual rejected the epsilon boundary") ||
        !check(!stat_lib::nearly_not_equal(0.0, 0.5 * EPS), "FloatNotEqual accepted a sub-epsilon difference")) return 1;
    if (!check((-3.0) * (-3.0) == 9.0, "Sqr failed") ||
        !check(std::max(-2.0, 3.0) == 3.0 && std::max(4.0, 3.0) == 4.0, "Max failed") ||
        !check(std::min(-2.0, 3.0) == -2.0 && std::min(4.0, 3.0) == 3.0, "Min failed") ||
        !check(stat_lib::sign(-3.0, 2.0) == 3.0 && stat_lib::sign(3.0, -2.0) == -3.0 &&
                   stat_lib::sign(-3.0, 0.0) == 3.0,
               "Sign failed")) return 1;
    return 0;
}

int test_beta_gamma_distributions() {
    const double alpha = 2.5;
    const double beta = 3.5;
    for (double value : {0.0, 0.2, 0.8, 1.0}) {
        if (!expect_close(distributions::incomplete_beta(alpha, beta, value), boost::math::ibeta(alpha, beta, value), 3e-8,
                          "incompleteBeta differs from Boost.Math", 3e-8)) return 1;
    }

    const boost::math::students_t students_t(7.0);
    if (!expect_close(distributions::student_t(7.0, 0.0, true), 1.0, 0.0, "two-sided t probability at zero failed") ||
        !expect_close(distributions::student_t(7.0, 0.0, false), 0.5, 0.0, "one-sided t probability at zero failed") ||
        !expect_close(distributions::student_t(7.0, 1.75, true),
                      2.0 * boost::math::cdf(boost::math::complement(students_t, 1.75)), 3e-8,
                      "two-sided t probability differs from Boost.Math", 3e-8) ||
        !expect_close(distributions::student_t(7.0, 1.75, false),
                      boost::math::cdf(boost::math::complement(students_t, 1.75)), 3e-8,
                      "one-sided t probability differs from Boost.Math", 3e-8)) return 1;

    const boost::math::chi_squared chi_squared(4.0);
    for (double value : {0.0, 3.7, 12.0}) {
        if (!expect_close(distributions::chi_square_upper(4.0, value), boost::math::cdf(boost::math::complement(chi_squared, value)),
                          3e-8, "chi-square upper tail differs from Boost.Math", 3e-8)) return 1;
    }
    return 0;
}

int test_inverse_distributions() {
    const boost::math::chi_squared chi_squared(4.0);
    if (!expect_close(distributions::chi_square_quantile(0.05, 4.0),
                      boost::math::quantile(boost::math::complement(chi_squared, 0.05)),
                      2e-5, "chiSquareQuantile differs from the Boost.Math upper-tail quantile")) return 1;
    return 0;
}

int test_fdr_and_interpolation() {
    const std::vector<double> adjusted = distributions::benjamini_hochberg({0.04, 0.001, 0.02, 0.9});
    const std::vector<double> expected{0.04 * 4.0 / 3.0, 0.004, 0.04, 0.9};
    if (!check(adjusted.size() == expected.size(), "benjaminiHochberg returned the wrong size")) return 1;
    for (std::size_t i = 0; i < expected.size(); i++) {
        if (!expect_close(adjusted[i], expected[i], 1e-15, "benjaminiHochberg returned an incorrect q-value")) return 1;
    }
    if (!check(distributions::benjamini_hochberg({}).empty(), "benjaminiHochberg empty input failed")) return 1;
    return 0;
}

int test_normal_and_chisq_distributions() {
    const boost::math::normal normal(0.0, 1.0);
    for (double value : {-2.0, -1.0, 0.0, 0.75, 3.0}) {
        const double exact_upper = 0.5 * std::erfc(value / std::sqrt(2.0));
        const double exact_density = std::exp(-0.5 * value * value) / std::sqrt(2.0 * std::acos(-1.0));
        if (!expect_close(liability_scale::normal_upper(value), exact_upper, 2e-7, "normalUpper differs from std::erfc") ||
            !expect_close(liability_scale::normal_density(value), exact_density, 1e-8, "normalDensity differs from the normal density")) return 1;
    }
    if (!expect_close(liability_scale::normal_quantile(0.5), 0.0, 2e-8, "normalQuantile median failed") ||
        !expect_close(liability_scale::normal_quantile(0.975, false), boost::math::quantile(boost::math::complement(normal, 0.975)),
                      2e-6, "upper-tail normalQuantile differs from Boost.Math") ||
        !expect_close(liability_scale::normal_quantile(0.975, true), boost::math::quantile(normal, 0.975),
                      2e-6, "default lower-tail normalQuantile differs from Boost.Math") ||
        !expect_close(liability_scale::normal_quantile(0.025, true), boost::math::quantile(normal, 0.025),
                      2e-6, "default lower-tail normalQuantile negative quantile differs from Boost.Math")) return 1;

    const boost::math::chi_squared chi_squared(4.0);
    if (!check(distributions::chi_square_upper_sentinel(-1.0, 4.0) == -9.0, "pchisq negative-input sentinel failed") ||
        !expect_close(distributions::chi_square_upper_sentinel(0.0, 4.0), 1.0, 1e-14, "pchisq at zero failed") ||
        !expect_close(distributions::chi_square_upper_sentinel(5.0, 4.0), boost::math::cdf(boost::math::complement(chi_squared, 5.0)),
                      2e-12, "pchisq differs from Boost.Math") ||
        !check(distributions::chi_square_quantile(-0.01, 4.0) == -9.0, "qchisq negative-input sentinel failed") ||
        !check(distributions::chi_square_quantile(1.0, 4.0) == 0.0, "qchisq at one should be zero") ||
        !expect_close(distributions::chi_square_quantile(0.05, 4.0), boost::math::quantile(boost::math::complement(chi_squared, 0.05)),
                      3e-9, "qchisq differs from Boost.Math")) return 1;
    const double infinity = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const boost::math::chi_squared fractional_df(2.5);
    if (!check(distributions::chi_square_upper_sentinel(infinity, 4.0) == 0.0, "pchisq infinite-input behavior failed") ||
        !check(distributions::chi_square_upper_sentinel(1.0, 0.0) == -9.0, "pchisq invalid-df sentinel failed") ||
        !check(std::isnan(distributions::chi_square_upper_sentinel(nan, 4.0)), "pchisq NaN input was not propagated") ||
        !check(std::isnan(stat_lib::pchisq(-1.0, 4)) || !std::isnan(stat_lib::pchisq(infinity, 4.0)),
               "StatLib invalid-input behavior failed") ||
        !expect_close(stat_lib::pchisq(5.0, 4), boost::math::cdf(boost::math::complement(chi_squared, 5.0)),
                      2e-12, "StatLib integer-df overload differs") ||
        !expect_close(stat_lib::pchisq(5.0, 4.0), boost::math::cdf(boost::math::complement(chi_squared, 5.0)),
                      2e-12, "StatLib floating-df overload differs") ||
        !expect_close(distributions::chi_square_upper_sentinel(5.0, 2.5), boost::math::cdf(boost::math::complement(fractional_df, 5.0)),
                      2e-12, "pchisq fractional-df result differs")) return 1;
    const boost::math::chi_squared chi_squared_one(1.0);
    if (!check(distributions::chi_square_quantile(0.0, 1.0) == -9.0, "qchisq zero-input sentinel failed") ||
        !check(distributions::chi_square_quantile(infinity, 1.0) == 0.0, "qchisq infinite-input behavior failed") ||
        !check(distributions::chi_square_quantile(nan, 1.0) == -9.0, "qchisq NaN-input sentinel failed") ||
        !check(std::isinf(stat_lib::qchisqd1(0.0)) || !std::isnan(stat_lib::qchisqd1(infinity)),
               "StatLib qchisqd1 boundary behavior failed") ||
        !expect_close(distributions::chi_square_quantile(0.05, 1.0), boost::math::quantile(boost::math::complement(chi_squared_one, 0.05)),
                      2e-8, "qchisq df-one delegation differs") ||
        !expect_close(distributions::chi_square_quantile(0.05, 2.5), boost::math::quantile(boost::math::complement(fractional_df, 0.05)),
                      3e-9, "qchisq fractional-df result differs")) return 1;
    return 0;
}

int test_weighted_chisq_and_vectors() {
    Eigen::VectorXd zero_weights = Eigen::VectorXd::Zero(2);
    if (!check(distributions::weighted_chi_square_upper(1.0, zero_weights) == 2.0,
               "pchisqsum zero-weight sentinel failed")) return 1;

    Eigen::VectorXd unit_weights = Eigen::VectorXd::Ones(2);
    if (!expect_close(distributions::weighted_chi_square_upper(2.0, unit_weights), std::exp(-1.0), 2e-10,
                      "weighted chi-square mean fallback should equal the chi-square two tail") ||
        !expect_close(distributions::weighted_chi_square_upper(4.0, unit_weights), std::exp(-2.0), 2e-3,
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
