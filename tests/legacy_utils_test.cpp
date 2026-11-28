#include "analysis/Distributions.h"
#include "analysis/LiabilityScale.h"
#include "analysis/StatLib.h"

#include "infra/CommFunc.h"

#include "legacy/StatFunc.h"
#include "legacy/StrFunc.h"

#include <Eigen/Dense>

#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/fisher_f.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/students_t.hpp>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/gamma.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool expect_close(double actual, double expected, double abs_tolerance,
                  const char *message, double rel_tolerance = 0.0) {
    const double tolerance = abs_tolerance + rel_tolerance * std::abs(expected);
    if(std::isfinite(actual) && std::isfinite(expected) &&
       std::abs(actual - expected) <= tolerance) return true;
    std::cerr << std::setprecision(17) << message << ": expected " << expected
              << ", got " << actual << ", tolerance " << tolerance << std::endl;
    return false;
}

int test_string_utils() {
    std::vector<std::string> fields{"stale"};
    const std::string text = "  alpha,beta;;gamma\t delta \n";
    if(!check(StrFunc::split_string(text, fields) == 4, "split_string returned the wrong field count") ||
       !check(fields == std::vector<std::string>({"alpha", "beta", "gamma", "delta"}),
              "split_string did not split and trim fields correctly")) return 1;
    if(!check(StrFunc::split_string("one::two|three", fields, ":|") == 3,
              "split_string custom separators failed") ||
       !check(fields == std::vector<std::string>({"one", "two", "three"}),
              "split_string custom separator fields differ")) return 1;
    fields.clear();
    if(!check(StrFunc::split_string("", fields) == 0 && fields.empty(),
              "split_string empty input failed")) return 1;
    if(!check(StrFunc::split_string(" ,;\t", fields) == 0 && fields.empty(),
              "split_string separator-only input failed")) return 1;

    if(!check(StrFunc::first_string("alpha.beta.gamma", '.') == "alpha",
              "first_string did not return the first field") ||
       !check(StrFunc::first_string("alpha", '.').empty(),
              "first_string without a separator should be empty") ||
       !check(StrFunc::last_string("alpha.beta.gamma", '.') == "gamma",
              "last_string did not return the last field") ||
       !check(StrFunc::last_string("alpha.beta.", '.').empty(),
              "last_string with a trailing separator should be empty") ||
       !check(StrFunc::last_string("alpha", '.').empty(),
              "last_string without a separator should be empty")) return 1;

    std::string mixed = "AbC-xYz 019";
    StrFunc::to_upper(mixed);
    if(!check(mixed == "ABC-XYZ 019", "to_upper changed ASCII text incorrectly")) return 1;
    StrFunc::to_lower(mixed);
    if(!check(mixed == "abc-xyz 019", "to_lower changed ASCII text incorrectly")) return 1;
    if(!check(StrFunc::get_sub_str("zero one  two", 2) == "two",
              "get_sub_str returned the wrong token")) return 1;

    if(!check(StrFunc::StrEqual("Alpha-1", "alpha-1"), "case-insensitive StrEqual failed") ||
       !check(!StrFunc::StrEqual("Alpha", "alpha", false), "case-sensitive StrEqual ignored case") ||
       !check(StrFunc::StrEqual("Alpha", "Alpha", false), "case-sensitive StrEqual rejected equality") ||
       !check(!StrFunc::StrEqual("Alpha", "Alphb"), "StrEqual accepted different strings")) return 1;
    if(!check(StrFunc::StrVecEqual({"ignored", "same"}, {"different", "same"}, 1),
              "StrVecEqual did not honor its starting position") ||
       !check(!StrFunc::StrVecEqual({"ignored", "same"}, {"different", "same"}, 0),
              "StrVecEqual missed a compared difference") ||
       !check(!StrFunc::StrVecEqual({"one"}, {"one", "two"}, 0),
              "StrVecEqual accepted different lengths")) return 1;

    std::string quoted;
    if(!check(StrFunc::str_within_quto("prefix \"quoted text\" suffix", quoted) && quoted == "quoted text",
              "str_within_quto did not extract quoted text") ||
       !check(StrFunc::str_within_quto("\"\"", quoted) && quoted.empty(),
              "str_within_quto rejected empty quoted text") ||
       !check(!StrFunc::str_within_quto("no quotes", quoted), "str_within_quto accepted missing quotes") ||
       !check(!StrFunc::str_within_quto("one\"quote", quoted), "str_within_quto accepted one quote")) return 1;

    std::vector<std::string> names{"Alpha", "beta", "GAMMA"};
    const auto original_names = names;
    auto found = StrFunc::find(names, std::string("BeTa"));
    if(!check(found == names.begin() + 1, "case-insensitive vector find returned the wrong iterator") ||
       !check(StrFunc::find(names, std::string("missing")) == names.end(),
              "case-insensitive vector find did not return end for a miss") ||
       !check(names == original_names, "case-insensitive vector find modified its input")) return 1;

    std::string searchable = "aXbY";
    const std::string original_searchable = searchable;
    if(!check(StrFunc::find(searchable, 'B') == searchable.begin() + 2,
              "case-insensitive character find returned the wrong iterator") ||
       !check(StrFunc::find(searchable, 'x') == searchable.begin() + 1,
              "case-insensitive character find missed uppercase text") ||
       !check(StrFunc::find(searchable, 'q') == searchable.end(),
              "case-insensitive character find did not return end for a miss") ||
       !check(searchable == original_searchable, "case-insensitive character find modified its input")) return 1;

    std::istringstream input("# Target in a comment\n,;\nother,ignored\nTaRgEt value\n");
    if(!check(StrFunc::goto_str(input, "target"), "goto_str did not find case-insensitive text")) return 1;
    std::string next;
    input >> next;
    if(!check(next == "value", "goto_str left the stream at the wrong position")) return 1;
    std::istringstream missing("alpha\nbeta\n");
    if(!check(!StrFunc::goto_str(missing, "target"), "goto_str found absent text")) return 1;
    StrFunc::rewind_if(missing);
    std::string first_line;
    std::getline(missing, first_line);
    if(!check(first_line == "alpha", "rewind_if did not clear flags and rewind the stream")) return 1;

    std::vector<int> matches{99};
    StrFunc::match({"b", "missing", "a", "c"}, {"a", "b", "b"}, matches);
    if(!check(matches == std::vector<int>({1, -9, 0, -9}),
              "match returned incorrect indices or missing markers")) return 1;
    if(!check(StrFunc::i_compare("aBc-123", "AbC-123"), "i_compare rejected case-only differences") ||
       !check(!StrFunc::i_compare("abc", "abd"), "i_compare accepted different text") ||
       !check(!StrFunc::i_compare("abc", "abcd"), "i_compare accepted different lengths")) return 1;
    return 0;
}

int test_common_utils() {
    if(!check(CommFunc::Abs(-3.5) == 3.5 && CommFunc::Abs(3.5) == 3.5 && CommFunc::Abs(0.0) == 0.0,
              "Abs failed")) return 1;
    if(!check(CommFunc::sum({}) == 0.0, "sum of an empty vector should be zero") ||
       !expect_close(CommFunc::sum({1.5, -2.0, 4.25}), 3.75, 0.0, "sum returned the wrong value") ||
       !expect_close(CommFunc::mean({1.5, -2.0, 4.25}), 1.25, 1e-15, "mean returned the wrong value")) return 1;

    const std::vector<double> odd{9.0, 1.0, 5.0};
    const auto odd_copy = odd;
    if(!check(CommFunc::median(odd) == 5.0, "odd-sized median failed") ||
       !check(odd == odd_copy, "median modified its input") ||
       !check(CommFunc::median({9.0, 1.0, 5.0, 3.0}) == 4.0, "even-sized median failed") ||
       !check(CommFunc::median({-2.5}) == -2.5, "single-element median failed")) return 1;

    const std::vector<double> sorted{0.0, 10.0, 20.0, 30.0};
    if(!expect_close(CommFunc::quantile(sorted, 0.0), 0.0, 0.0, "minimum quantile failed") ||
       !expect_close(CommFunc::quantile(sorted, 0.25), 7.5, 1e-15, "first-quartile interpolation failed") ||
       !expect_close(CommFunc::quantile(sorted, 0.5), 15.0, 1e-15, "median quantile interpolation failed") ||
       !expect_close(CommFunc::quantile(sorted, 1.0), 30.0, 0.0, "maximum quantile failed")) return 1;
    Eigen::VectorXd eigen_values(4);
    eigen_values << 0.0, 10.0, 20.0, 30.0;
    if(!expect_close(CommFunc::quantile(eigen_values, 0.4), 12.0, 1e-14,
                     "Eigen quantile interpolation failed")) return 1;
    const std::vector<double> empty;
    Eigen::VectorXd empty_eigen(0);
    if(!check(std::isnan(CommFunc::quantile(empty, 0.5)), "empty vector quantile should be NaN") ||
       !check(std::isnan(CommFunc::quantile(empty_eigen, 0.5)), "empty Eigen quantile should be NaN")) return 1;

    const std::vector<double> x{1.0, 2.0, 4.0};
    const std::vector<double> y{2.0, 1.0, 5.0};
    if(!expect_close(CommFunc::var(x), 7.0 / 3.0, 2e-15, "sample variance failed") ||
       !expect_close(CommFunc::cov(x, y), 8.0 / 3.0, 2e-15, "sample covariance failed") ||
       !check(CommFunc::var({}) == 0.0 && CommFunc::var({4.0}) == 0.0,
              "degenerate sample variance should be zero")) return 1;

    constexpr double eps = std::numeric_limits<double>::epsilon();
    if(!check(CommFunc::FloatEqual(1.25, 1.25), "FloatEqual rejected exact equality") ||
       !check(CommFunc::FloatEqual(0.0, 0.5 * eps), "FloatEqual rejected a sub-epsilon difference") ||
       !check(!CommFunc::FloatEqual(0.0, eps), "FloatEqual accepted the epsilon boundary") ||
       !check(CommFunc::FloatNotEqual(0.0, eps), "FloatNotEqual rejected the epsilon boundary") ||
       !check(!CommFunc::FloatNotEqual(0.0, 0.5 * eps), "FloatNotEqual accepted a sub-epsilon difference")) return 1;
    if(!check(CommFunc::Sqr(-3.0) == 9.0, "Sqr failed") ||
       !check(CommFunc::Max(-2.0, 3.0) == 3.0 && CommFunc::Max(4.0, 3.0) == 4.0, "Max failed") ||
       !check(CommFunc::Min(-2.0, 3.0) == -2.0 && CommFunc::Min(4.0, 3.0) == 3.0, "Min failed") ||
       !check(CommFunc::Sign(-3.0, 2.0) == 3.0 && CommFunc::Sign(3.0, -2.0) == -3.0 &&
              CommFunc::Sign(-3.0, 0.0) == 3.0, "Sign failed")) return 1;
    return 0;
}

int test_beta_gamma_distributions() {
    using boost::math::complement;
    const double a = 2.5;
    const double b = 3.5;
    for(double x : {0.0, 0.2, 0.8, 1.0}) {
        if(!expect_close(StatFunc::betai(a, b, x), boost::math::ibeta(a, b, x), 3e-8,
                         "betai differs from Boost.Math", 3e-8)) return 1;
    }
    for(double x : {0.5, 1.0, 5.0, 20.0}) {
        if(!expect_close(StatFunc::gammln(x), std::lgamma(x), 2e-12,
                         "gammln differs from std::lgamma", 2e-12)) return 1;
    }

    const boost::math::students_t students_t(7.0);
    if(!expect_close(StatFunc::t_prob(7.0, 0.0, true), 1.0, 0.0, "two-sided t probability at zero failed") ||
       !expect_close(StatFunc::t_prob(7.0, 0.0, false), 0.5, 0.0, "one-sided t probability at zero failed") ||
       !expect_close(StatFunc::t_prob(7.0, 1.75, true),
                     2.0 * boost::math::cdf(complement(students_t, 1.75)), 3e-8,
                     "two-sided t probability differs from Boost.Math", 3e-8) ||
       !expect_close(StatFunc::t_prob(7.0, 1.75, false),
                     boost::math::cdf(complement(students_t, 1.75)), 3e-8,
                     "one-sided t probability differs from Boost.Math", 3e-8)) return 1;

    const boost::math::fisher_f fisher_f(4.0, 9.0);
    if(!expect_close(StatFunc::F_prob(4.0, 9.0, 0.0), 1.0, 0.0, "F probability at zero failed") ||
       !expect_close(StatFunc::F_prob(4.0, 9.0, 2.5),
                     boost::math::cdf(complement(fisher_f, 2.5)), 3e-8,
                     "F probability differs from Boost.Math", 3e-8)) return 1;

    for(double x : {0.0, 1.5, 5.0}) {
        if(!expect_close(StatFunc::gammp(2.0, x), boost::math::gamma_p(2.0, x), 3e-8,
                         "regularized gamma P differs from Boost.Math", 3e-8)) return 1;
    }
    const boost::math::chi_squared chi_squared(4.0);
    for(double x : {0.0, 3.7, 12.0}) {
        if(!expect_close(StatFunc::chi_prob(4.0, x), boost::math::cdf(complement(chi_squared, x)),
                         3e-8, "chi-square upper tail differs from Boost.Math", 3e-8)) return 1;
    }

    double value = -1.0;
    double log_gamma = 0.0;
    StatFunc::gser(value, 2.0, 1.5, log_gamma);
    if(!expect_close(value, boost::math::gamma_p(2.0, 1.5), 3e-8, "gser series value failed") ||
       !expect_close(log_gamma, std::lgamma(2.0), 2e-12, "gser log-gamma output failed")) return 1;
    StatFunc::gser(value, 2.0, 0.0, log_gamma);
    if(!check(value == 0.0, "gser at zero should be zero")) return 1;
    StatFunc::gcf(value, 2.0, 5.0, log_gamma);
    if(!expect_close(value, boost::math::gamma_q(2.0, 5.0), 3e-8, "gcf continued fraction failed", 3e-8) ||
       !expect_close(log_gamma, std::lgamma(2.0), 2e-12, "gcf log-gamma output failed")) return 1;
    return 0;
}

int test_inverse_distributions() {
    using boost::math::complement;
    const boost::math::chi_squared chi_squared(4.0);
    const boost::math::students_t students_t(7.0);
    const boost::math::fisher_f fisher_f(4.0, 9.0);
    if(!expect_close(StatFunc::chi_val(4.0, 0.05), boost::math::quantile(complement(chi_squared, 0.05)),
                     2e-5, "chi_val differs from the Boost.Math upper-tail quantile") ||
       !expect_close(StatFunc::t_val(7.0, 0.025), boost::math::quantile(complement(students_t, 0.025)),
                     2e-5, "t_val differs from the Boost.Math upper-tail quantile") ||
       !expect_close(StatFunc::F_val(4.0, 9.0, 0.05), boost::math::quantile(complement(fisher_f, 0.05)),
                     2e-5, "F_val differs from the Boost.Math upper-tail quantile")) return 1;
    return 0;
}

int test_fdr_and_interpolation() {
    const std::vector<double> p_values{0.01, 0.04, 0.3, 0.8};
    if(!expect_close(StatFunc::ControlFDR(p_values, 0.2, false), 0.1, 0.0,
                     "ControlFDR selected the wrong Benjamini-Hochberg threshold") ||
       !expect_close(StatFunc::ControlFDR({0.2, 0.3, 0.4, 0.5}, 0.05, false), -1.0, 0.0,
                     "ControlFDR should report no threshold when no p-value qualifies") ||
       !expect_close(StatFunc::ControlFDR({0.2, 0.3, 0.4, 0.5}, 0.05, true), 0.05, 0.0,
                     "restricted ControlFDR should return alpha at the final rank")) return 1;

    const std::vector<double> adjusted = StatFunc::ControlFDR_BH({0.04, 0.001, 0.02, 0.9});
    const std::vector<double> expected{0.04 * 4.0 / 3.0, 0.004, 0.04, 0.9};
    if(!check(adjusted.size() == expected.size(), "ControlFDR_BH returned the wrong size")) return 1;
    for(std::size_t i = 0; i < expected.size(); i++) {
        if(!expect_close(adjusted[i], expected[i], 1e-15, "ControlFDR_BH returned an incorrect q-value")) return 1;
    }
    if(!check(StatFunc::ControlFDR_BH({}).empty(), "ControlFDR_BH empty input failed")) return 1;

    std::vector<double> x{0.0, 1.0, 2.0};
    std::vector<double> y{0.0, 1.0, 4.0};
    std::vector<double> second_derivative(3);
    StatFunc::spline(x, y, 0.0, 4.0, second_derivative);
    for(double value : second_derivative) {
        if(!expect_close(value, 2.0, 2e-12, "clamped spline second derivative of x squared failed")) return 1;
    }
    double interpolated = 0.0;
    StatFunc::splint(x, y, second_derivative, 0.5, interpolated);
    if(!expect_close(interpolated, 0.25, 2e-12, "clamped spline interpolation failed")) return 1;
    StatFunc::splint(x, y, second_derivative, 1.5, interpolated);
    if(!expect_close(interpolated, 2.25, 2e-12, "clamped spline second interval failed")) return 1;

    x = {-1.0, 0.0, 2.0};
    y = {-1.0, 1.0, 5.0};
    StatFunc::spline(x, y, 1e30, 1e30, second_derivative);
    StatFunc::splint(x, y, second_derivative, 0.5, interpolated);
    if(!expect_close(interpolated, 2.0, 2e-12, "natural spline of linear data failed")) return 1;
    return 0;
}

int test_normal_and_chisq_distributions() {
    using boost::math::complement;
    const boost::math::normal normal(0.0, 1.0);
    for(double x : {0.0, 0.25, 1.0, 2.0}) {
        if(!expect_close(StatFunc::erf(x), std::erf(x), 3e-7, "erf differs from std::erf", 3e-7)) return 1;
    }
    for(double x : {-2.0, -1.0, 0.0, 0.75, 3.0}) {
        const double exact_upper = 0.5 * std::erfc(x / std::sqrt(2.0));
        const double exact_density = std::exp(-0.5 * x * x) / std::sqrt(2.0 * std::acos(-1.0));
        if(!expect_close(LiabilityScale::normalUpper(x), exact_upper, 2e-7, "normalUpper differs from std::erfc") ||
           !expect_close(LiabilityScale::normalDensity(x), exact_density, 1e-8, "normalDensity differs from the normal density")) return 1;
    }
    if(!expect_close(LiabilityScale::normalQuantile(0.5), 0.0, 2e-8, "normalQuantile median failed") ||
       !expect_close(LiabilityScale::normalQuantile(0.975, false), boost::math::quantile(complement(normal, 0.975)),
                     2e-6, "upper-tail normalQuantile differs from Boost.Math") ||
       !expect_close(LiabilityScale::normalQuantile(0.975, true), boost::math::quantile(normal, 0.975),
                     2e-6, "default lower-tail normalQuantile differs from Boost.Math") ||
       !expect_close(LiabilityScale::normalQuantile(0.025, true), boost::math::quantile(normal, 0.025),
                     2e-6, "default lower-tail normalQuantile negative quantile differs from Boost.Math")) return 1;

    const boost::math::chi_squared chi_squared(4.0);
    if(!check(StatFunc::pchisq(-1.0, 4.0) == -9.0, "pchisq negative-input sentinel failed") ||
       !expect_close(StatFunc::pchisq(0.0, 4.0), 1.0, 1e-14, "pchisq at zero failed") ||
       !expect_close(StatFunc::pchisq(5.0, 4.0), boost::math::cdf(complement(chi_squared, 5.0)),
                     2e-12, "pchisq differs from Boost.Math") ||
       !check(StatFunc::qchisq(-0.01, 4.0) == -9.0, "qchisq negative-input sentinel failed") ||
       !check(StatFunc::qchisq(1.0, 4.0) == 0.0, "qchisq at one should be zero") ||
       !expect_close(StatFunc::qchisq(0.05, 4.0), boost::math::quantile(complement(chi_squared, 0.05)),
                     3e-9, "qchisq differs from Boost.Math")) return 1;
    const double infinity = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const boost::math::chi_squared fractional_df(2.5);
    if(!check(StatFunc::pchisq(infinity, 4.0) == 0.0, "pchisq infinite-input behavior failed") ||
        !check(StatFunc::pchisq(1.0, 0.0) == -9.0, "pchisq invalid-df sentinel failed") ||
        !check(std::isnan(StatFunc::pchisq(nan, 4.0)), "pchisq NaN input was not propagated") ||
        !check(std::isnan(StatLib::pchisq(-1.0, 4)) || !std::isnan(StatLib::pchisq(infinity, 4.0)),
               "StatLib invalid-input behavior failed") ||
        !expect_close(StatLib::pchisq(5.0, 4), boost::math::cdf(complement(chi_squared, 5.0)),
                      2e-12, "StatLib integer-df overload differs") ||
        !expect_close(StatLib::pchisq(5.0, 4.0), boost::math::cdf(complement(chi_squared, 5.0)),
                      2e-12, "StatLib floating-df overload differs") ||
        !expect_close(StatFunc::pchisq(5.0, 2.5), boost::math::cdf(complement(fractional_df, 5.0)),
                      2e-12, "pchisq fractional-df result differs")) return 1;
    const boost::math::chi_squared chi_squared_one(1.0);
    if(!check(StatFunc::qchisq(0.0, 1.0) == -9.0, "qchisq zero-input sentinel failed") ||
        !check(StatFunc::qchisq(infinity, 1.0) == 0.0, "qchisq infinite-input behavior failed") ||
        !check(StatFunc::qchisq(nan, 1.0) == -9.0, "qchisq NaN-input sentinel failed") ||
        !check(std::isinf(StatLib::qchisqd1(0.0)) || !std::isnan(StatLib::qchisqd1(infinity)),
               "StatLib qchisqd1 boundary behavior failed") ||
        !expect_close(StatFunc::qchisq(0.05, 1.0), boost::math::quantile(complement(chi_squared_one, 0.05)),
                      2e-8, "qchisq df-one delegation differs") ||
        !expect_close(StatFunc::qchisq(0.05, 2.5), boost::math::quantile(complement(fractional_df, 0.05)),
                      3e-9, "qchisq fractional-df result differs")) return 1;
    return 0;
}

int test_weighted_chisq_and_vectors() {
    Eigen::VectorXd weights(2);
    weights << 1.0, 2.0;
    constexpr double zeta = 0.1;
    const double expected_k = -0.5 * (std::log(0.8) + std::log(0.6));
    const double expected_kp = 1.0 / 0.8 + 2.0 / 0.6;
    const double expected_kpp = 2.0 * (1.0 / (0.8 * 0.8) + 4.0 / (0.6 * 0.6));
    if(!expect_close(StatFunc::K(zeta, weights), expected_k, 2e-15, "cumulant generating function failed") ||
       !expect_close(StatFunc::Kp(zeta, weights), expected_kp, 2e-14, "cumulant first derivative failed") ||
       !expect_close(StatFunc::Kpp(zeta, weights), expected_kpp, 2e-13, "cumulant second derivative failed") ||
       !expect_close(StatFunc::Kp_min_x(zeta, weights, 2.0), expected_kp - 2.0, 2e-14,
                     "Kp_min_x failed")) return 1;

    const double root = StatFunc::Brents_Kp_min_x(weights, 3.0, -1.0, 0.499995, 1e-10);
    if(!expect_close(root, 0.0, 2e-8, "Brent root at the weighted mean failed") ||
       !expect_close(StatFunc::Kp(root, weights), 3.0, 2e-7, "Brent root does not solve Kp=x")) return 1;

    Eigen::VectorXd moment_weights(3);
    moment_weights << 1.0, 2.0, 3.0;
    const double sum = moment_weights.sum();
    const double square_sum = moment_weights.dot(moment_weights);
    const double scale = square_sum / sum;
    const double df = sum * sum / square_sum;
    const boost::math::chi_squared moment_chisq(df);
    using boost::math::complement;
    if(!expect_close(StatFunc::psatt(5.0, moment_weights),
                     boost::math::cdf(complement(moment_chisq, 5.0 / scale)), 2e-12,
                     "Satterthwaite weighted chi-square approximation failed")) return 1;

    Eigen::VectorXd zero_weights = Eigen::VectorXd::Zero(2);
    if(!check(StatFunc::psadd(1.0, zero_weights) == 2.0, "psadd zero-weight sentinel failed") ||
       !check(StatFunc::psatt(1.0, zero_weights) == 2.0, "psatt zero-weight sentinel failed") ||
       !check(Distributions::weightedChiSquareUpper(1.0, zero_weights) == 2.0,
              "pchisqsum zero-weight sentinel failed")) return 1;

    Eigen::VectorXd unit_weights = Eigen::VectorXd::Ones(2);
    if(!expect_close(Distributions::weightedChiSquareUpper(2.0, unit_weights), std::exp(-1.0), 2e-10,
                     "weighted chi-square mean fallback should equal the chi-square two tail") ||
       !expect_close(StatFunc::psadd(4.0, unit_weights), std::exp(-2.0), 2e-3,
                     "saddlepoint tail is not close to the exact chi-square two tail") ||
       !expect_close(Distributions::weightedChiSquareUpper(4.0, unit_weights), std::exp(-2.0), 2e-3,
                     "weighted chi-sum tail is not close to the exact chi-square two tail")) return 1;

    if(!check(StatFunc::sort_re_index({0.2, 3.0, -1.0, 2.5}) == std::vector<std::size_t>({1, 3, 0, 2}),
              "sort_re_index did not return descending indices") ||
       !check(StatFunc::sort_re_index({}).empty(), "sort_re_index empty input failed")) return 1;

    int seed = -1;
    std::vector<double> samples{1.0};
    StatFunc::gasdev_seq(seed, samples, 4, 0.0);
    if(!check(samples == std::vector<double>(4, 0.0), "zero-variance gasdev_seq should return zeros")) return 1;
    StatFunc::gasdev_seq(seed, samples, 16, 0.5);
    if(!check(samples.size() == 16, "gasdev_seq returned the wrong sample count")) return 1;
    const double mean = std::accumulate(samples.begin(), samples.end(), 0.0) / samples.size();
    const double variance = std::accumulate(samples.begin(), samples.end(), 0.0,
        [mean](double total, double value) { return total + (value - mean) * (value - mean); }) / (samples.size() - 1);
    if(!expect_close(mean, 0.0, 1e-10, "normalized gasdev_seq mean failed") ||
        !expect_close(variance, 0.5, 1e-10, "normalized gasdev_seq variance failed")) return 1;
    return 0;
}

}

int main() {
    if(int result = test_string_utils()) return result;
    if(int result = test_common_utils()) return result;
    if(int result = test_beta_gamma_distributions()) return result;
    if(int result = test_inverse_distributions()) return result;
    if(int result = test_fdr_and_interpolation()) return result;
    if(int result = test_normal_and_chisq_distributions()) return result;
    if(int result = test_weighted_chisq_and_vectors()) return result;
    return 0;
}
