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

bool check_close(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

bool check_different(double actual, double alternative, double margin, const char* message) {
    if (std::abs(actual - alternative) > margin) return true;
    std::cerr << message << ": " << actual << " is too close to " << alternative << std::endl;
    return false;
}

template <typename Scalar>
bool check_vector(const reml_initialization::Vector<Scalar>& actual,
                  const reml_initialization::Vector<Scalar>& expected,
                  double tolerance, const char* label) {
    if (!check(actual.size() == expected.size(), "vector dimensions differ")) return false;
    const int num_values = static_cast<int>(actual.size());
    for (int i = 0; i < num_values; i++) {
        if (!check_close(static_cast<double>(actual[i]),
                         static_cast<double>(expected[i]), tolerance, label)) {
            std::cerr << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool check_vector_exact(const reml_initialization::Vector<Scalar>& actual,
                        const reml_initialization::Vector<Scalar>& expected,
                        const char* label) {
    if (!check(actual.size() == expected.size(), "vector dimensions differ")) return false;
    const int num_values = static_cast<int>(actual.size());
    for (int i = 0; i < num_values; i++) {
        if (!(actual[i] == expected[i])) {
            std::cerr << label << ": " << actual[i] << " != " << expected[i]
                      << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

using Layout = reml_initialization::Layout;

Layout univariate_layout(int component_count) {
    Layout layout;
    layout.component_count_ = component_count;
    layout.trait1_.resize(component_count);
    for (int i = 0; i < component_count; i++) layout.trait1_[i] = i;
    return layout;
}

Layout bivariate_layout(const std::vector<int>& trait1, const std::vector<int>& trait2,
                        const std::vector<int>& covariance) {
    Layout layout;
    layout.trait1_ = trait1;
    layout.trait2_ = trait2;
    layout.covariance_ = covariance;
    layout.component_count_ = static_cast<int>(trait1.size() + trait2.size() + covariance.size());
    return layout;
}

template <typename Scalar>
reml_initialization::Vector<Scalar> initialize(
    const std::vector<double>& prior_variances,
    const std::vector<double>& prior_proportions,
    double trait1_variance, double trait2_variance,
    const Layout& layout) {
    // A sentinel of the wrong size also proves that the routine resets the
    // output vector to the layout's component count.
    reml_initialization::Vector<Scalar> result(1);
    result[0] = static_cast<Scalar>(-123.0);
    reml_initialization::initialize(prior_variances, prior_proportions, trait1_variance,
                                    trait2_variance, layout, result);
    return result;
}

// Independent oracles below restate the documented input formulas. They never
// call the module under test.

template <typename Scalar>
reml_initialization::Vector<Scalar> oracle_univariate_default(double variance,
                                                              int component_count) {
    reml_initialization::Vector<Scalar> expected(component_count);
    for (int i = 0; i < component_count; i++) {
        expected[i] = static_cast<Scalar>(variance / component_count);
    }
    return expected;
}

template <typename Scalar>
reml_initialization::Vector<Scalar> oracle_univariate_absolute(
    double variance, const std::vector<double>& prior_variances,
    int component_count) {
    reml_initialization::Vector<Scalar> expected =
        reml_initialization::Vector<Scalar>::Zero(component_count);
    for (int i = 0; i + 1 < component_count; i++) {
        expected[i] = static_cast<Scalar>(prior_variances[i]);
    }
    if (prior_variances.size() < static_cast<std::size_t>(component_count)) {
        double copied = 0.0;
        for (int i = 0; i + 1 < component_count; i++) {
            copied += static_cast<double>(expected[i]);
        }
        expected[component_count - 1] = static_cast<Scalar>(variance - copied);
    } else {
        expected[component_count - 1] =
            static_cast<Scalar>(prior_variances[component_count - 1]);
    }
    return expected;
}

template <typename Scalar>
reml_initialization::Vector<Scalar> oracle_univariate_proportional(
    double variance, const std::vector<double>& prior_proportions,
    int component_count) {
    reml_initialization::Vector<Scalar> expected =
        reml_initialization::Vector<Scalar>::Zero(component_count);
    double total = 0.0;
    for (int i = 0; i + 1 < component_count; i++) {
        expected[i] = static_cast<Scalar>(prior_proportions[i] * variance);
        total += prior_proportions[i];
    }
    expected[component_count - 1] = static_cast<Scalar>((1.0 - total) * variance);
    return expected;
}

template <typename Scalar>
reml_initialization::Vector<Scalar> oracle_bivariate_default(
    const Layout& layout, double trait1_variance, double trait2_variance) {
    reml_initialization::Vector<Scalar> expected =
        reml_initialization::Vector<Scalar>::Zero(layout.component_count_);
    for (int pos : layout.trait1_) {
        expected[pos] = static_cast<Scalar>(trait1_variance / layout.trait1_.size());
    }
    for (int pos : layout.trait2_) {
        expected[pos] = static_cast<Scalar>(trait2_variance / layout.trait2_.size());
    }
    for (std::size_t i = 0; i < layout.covariance_.size(); i++) {
        // Scalar product and Scalar sqrt, matching the legacy expression order;
        // only the 0.5 multiply and the store widen to double/Scalar.
        expected[layout.covariance_[i]] = static_cast<Scalar>(0.5 * std::sqrt(
                                                                        expected[layout.trait1_[i]] * expected[layout.trait2_[i]]));
    }
    return expected;
}

template <typename Scalar>
reml_initialization::Vector<Scalar> oracle_bivariate_absolute(
    const std::vector<double>& prior_variances, int component_count) {
    reml_initialization::Vector<Scalar> expected(component_count);
    for (int i = 0; i < component_count; i++) {
        expected[i] = static_cast<Scalar>(prior_variances[i]);
    }
    return expected;
}

// Legacy bivariate proportional initialization: both traits' genetic
// proportions are scaled by trait 1's variance, trait 1's residual by trait 1's
// variance, trait 2's residual by trait 2's variance, and covariance
// proportions by sqrt(trait1Variance * trait2Variance).
template <typename Scalar>
reml_initialization::Vector<Scalar> oracle_bivariate_proportional(
    const Layout& layout, const std::vector<double>& prior_proportions,
    double trait1_variance, double trait2_variance) {
    reml_initialization::Vector<Scalar> expected =
        reml_initialization::Vector<Scalar>::Zero(layout.component_count_);
    double total = 0.0;
    for (std::size_t i = 0; i + 1 < layout.trait1_.size(); i++) {
        const int pos = layout.trait1_[i];
        expected[pos] = static_cast<Scalar>(prior_proportions[pos] * trait1_variance);
        total += prior_proportions[pos];
    }
    expected[layout.trait1_.back()] = static_cast<Scalar>((1.0 - total) * trait1_variance);

    total = 0.0;
    for (std::size_t i = 0; i + 1 < layout.trait2_.size(); i++) {
        const int pos = layout.trait2_[i];
        expected[pos] = static_cast<Scalar>(prior_proportions[pos] * trait1_variance);
        total += prior_proportions[pos];
    }
    expected[layout.trait2_.back()] = static_cast<Scalar>((1.0 - total) * trait2_variance);

    const double covariance_scale = std::sqrt(trait1_variance * trait2_variance);
    for (int pos : layout.covariance_) {
        expected[pos] = static_cast<Scalar>(prior_proportions[pos] * covariance_scale);
    }
    return expected;
}

template <typename Scalar>
bool test_univariate_default(double tolerance) {
    const int component_count = 3;
    const double variance = 4.0;
    const Layout layout = univariate_layout(component_count);

    const reml_initialization::Vector<Scalar> actual =
        initialize<Scalar>({}, {}, variance, 0.0, layout);
    if (!check_vector(actual, oracle_univariate_default<Scalar>(variance, component_count),
                      tolerance, "univariate default differs")) return false;

    const reml_initialization::Vector<Scalar> single =
        initialize<Scalar>({}, {}, variance, 0.0, univariate_layout(1));
    if (!check_vector(single, oracle_univariate_default<Scalar>(variance, 1),
                      tolerance, "univariate single-component default differs")) return false;
    return true;
}

template <typename Scalar>
bool test_univariate_absolute(double tolerance) {
    const int component_count = 3;
    const Layout layout = univariate_layout(component_count);

    // Full absolute priors are copied verbatim, including the supplied
    // residual, so the phenotypic variance is unused.
    const double variance = 2.0;
    const std::vector<double> full{0.75, 0.5, 1.25};
    const reml_initialization::Vector<Scalar> actual =
        initialize<Scalar>(full, {}, variance, 0.0, layout);
    if (!check_vector(actual, oracle_univariate_absolute<Scalar>(variance, full, component_count),
                      tolerance, "univariate full absolute differs")) return false;
    if (!check_close(static_cast<double>(actual[2]), 1.25, tolerance,
                     "univariate full absolute residual was not supplied verbatim")) return false;
    if (!check_different(static_cast<double>(actual[2]), variance - full[0] - full[1], 0.2,
                         "univariate full absolute used the short-prior residual formula")) {
        return false;
    }

    // A short absolute prior vector (componentCount - 1 entries) derives the
    // residual as trait variance minus the copied components.
    const std::vector<double> short_priors{0.75, 0.5};
    const reml_initialization::Vector<Scalar> short_actual =
        initialize<Scalar>(short_priors, {}, variance, 0.0, layout);
    if (!check_vector(short_actual,
                      oracle_univariate_absolute<Scalar>(variance, short_priors, component_count),
                      tolerance, "univariate short absolute differs")) return false;
    if (!check_close(static_cast<double>(short_actual[2]), variance - 1.25, tolerance,
                     "univariate short absolute residual formula differs")) return false;

    // Absolute priors take precedence over non-empty proportional priors.
    const reml_initialization::Vector<Scalar> priority =
        initialize<Scalar>(full, {0.1, 0.1}, variance, 0.0, layout);
    if (!check_vector(priority, oracle_univariate_absolute<Scalar>(variance, full, component_count),
                      tolerance, "univariate absolute priority differs")) return false;
    return true;
}

template <typename Scalar>
bool test_univariate_proportional(double tolerance) {
    const int component_count = 3;
    const Layout layout = univariate_layout(component_count);
    const double variance = 4.0;

    const std::vector<double> proportions{0.25, 0.5};
    const reml_initialization::Vector<Scalar> actual =
        initialize<Scalar>({}, proportions, variance, 0.0, layout);
    if (!check_vector(actual,
                      oracle_univariate_proportional<Scalar>(variance, proportions, component_count),
                      tolerance, "univariate proportional differs")) return false;
    // residual = (1 - 0.25 - 0.5) * 4
    if (!check_close(static_cast<double>(actual[2]), 1.0, tolerance,
                     "univariate proportional residual differs")) return false;

    // A prior sum of exactly 1.0 is legal and leaves a zero residual.
    const std::vector<double> boundary{0.25, 0.75};
    const reml_initialization::Vector<Scalar> boundary_actual =
        initialize<Scalar>({}, boundary, variance, 0.0, layout);
    if (!check_vector(boundary_actual,
                      oracle_univariate_proportional<Scalar>(variance, boundary, component_count),
                      tolerance, "univariate proportional boundary differs")) return false;
    if (!check_close(static_cast<double>(boundary_actual[2]), 0.0, tolerance,
                     "univariate proportional boundary residual is not zero")) return false;
    return true;
}

template <typename Scalar>
bool test_bivariate_default(double tolerance) {
    // Non-contiguous, out-of-order trait and covariance positions.
    const Layout layout = bivariate_layout({5, 2}, {4, 0}, {3, 1});
    const double trait1_variance = 4.0, trait2_variance = 9.0;

    const reml_initialization::Vector<Scalar> actual =
        initialize<Scalar>({}, {}, trait1_variance, trait2_variance, layout);
    if (!check_vector(actual,
                      oracle_bivariate_default<Scalar>(layout, trait1_variance, trait2_variance),
                      tolerance, "bivariate default differs")) return false;

    const double trait1_estimate = trait1_variance / layout.trait1_.size();
    const double trait2_estimate = trait2_variance / layout.trait2_.size();
    const double expected_covariance =
        0.5 * std::sqrt(trait1_estimate * trait2_estimate);
    for (int pos : layout.covariance_) {
        if (!check_close(static_cast<double>(actual[pos]), expected_covariance, tolerance,
                         "bivariate default covariance formula differs")) return false;
    }
    // 0.5 * sqrt(2 * 4.5) = 1.5, not sqrt(2 * 4.5) = 3.
    if (!check_different(static_cast<double>(actual[layout.covariance_[0]]),
                         std::sqrt(trait1_estimate * trait2_estimate), 0.5,
                         "bivariate default covariance is missing the 0.5 factor")) {
        return false;
    }
    // Trait positions are not covariance positions.
    if (!check_close(static_cast<double>(actual[5]), trait1_estimate, tolerance,
                     "bivariate default trait 1 position differs")) return false;
    if (!check_close(static_cast<double>(actual[0]), trait2_estimate, tolerance,
                     "bivariate default trait 2 position differs")) return false;
    return true;
}

template <typename Scalar>
bool test_bivariate_default_scalar_precision() {
    // 2.06 / 3 and 4.86 / 3 are non-binary-exact per-component estimates whose
    // Scalar product rounds differently from a double-promoted product. This
    // fixture pins the legacy Scalar evaluation order instead of accepting a
    // one-ulp approximation.
    const Layout layout = bivariate_layout({6, 2, 4}, {7, 1, 5}, {0, 3});
    const double trait1_variance = 2.06, trait2_variance = 4.86;
    const reml_initialization::Vector<Scalar> actual =
        initialize<Scalar>({}, {}, trait1_variance, trait2_variance, layout);
    const reml_initialization::Vector<Scalar> expected =
        oracle_bivariate_default<Scalar>(layout, trait1_variance, trait2_variance);
    if (!check_vector_exact(actual, expected,
                            "bivariate default Scalar-evaluated covariance differs")) {
        return false;
    }

    if constexpr (std::is_same<Scalar, float>::value) {
        const Scalar trait1_estimate = actual[layout.trait1_[0]];
        const Scalar trait2_estimate = actual[layout.trait2_[0]];
        const auto scalar_evaluated = static_cast<Scalar>(
            0.5 * std::sqrt(trait1_estimate * trait2_estimate));
        const auto double_evaluated = static_cast<Scalar>(
            0.5 * std::sqrt(static_cast<double>(trait1_estimate) * static_cast<double>(trait2_estimate)));
        if (!check(double_evaluated != scalar_evaluated,
                   "fixture cannot distinguish Scalar and double covariance products")) {
            return false;
        }
        for (int pos : layout.covariance_) {
            if (!check(actual[pos] == scalar_evaluated,
                       "bivariate default covariance is not the Scalar-evaluated value")) {
                return false;
            }
            if (!check(actual[pos] != double_evaluated,
                       "bivariate default covariance used the double-product shortcut")) {
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool test_bivariate_absolute(double tolerance) {
    const Layout layout = bivariate_layout({5, 2}, {4, 0}, {3, 1});
    const std::vector<double> prior_variances{0.1, 0.2, 0.3, 0.4, 0.5, 0.6};

    const reml_initialization::Vector<Scalar> actual =
        initialize<Scalar>(prior_variances, {0.6, 0.5, 0.4, 0.3, 0.2, 0.1},
                           4.0, 9.0, layout);
    if (!check_vector(actual,
                      oracle_bivariate_absolute<Scalar>(prior_variances, layout.component_count_),
                      tolerance, "bivariate absolute differs")) return false;
    // Every position is copied, including both residuals and covariances.
    if (!check_close(static_cast<double>(actual[2]), 0.3, tolerance,
                     "bivariate absolute trait 1 residual differs")) return false;
    if (!check_close(static_cast<double>(actual[0]), 0.1, tolerance,
                     "bivariate absolute trait 2 residual differs")) return false;
    if (!check_close(static_cast<double>(actual[3]), 0.4, tolerance,
                     "bivariate absolute covariance differs")) return false;
    return true;
}

template <typename Scalar>
bool test_bivariate_proportional(double tolerance) {
    // Non-contiguous, out-of-order trait and covariance positions.
    const Layout layout = bivariate_layout({5, 2}, {4, 0}, {3, 1});
    const double trait1_variance = 4.0, trait2_variance = 9.0;
    std::vector<double> proportions(6, 0.0);
    proportions[5] = 0.25; // trait 1 genetic
    proportions[2] = 0.9;  // trait 1 residual prior is ignored
    proportions[4] = 0.5;  // trait 2 genetic
    proportions[0] = 0.9;  // trait 2 residual prior is ignored
    proportions[3] = 0.1;  // covariance genetic
    proportions[1] = 0.2;  // covariance residual

    const reml_initialization::Vector<Scalar> actual =
        initialize<Scalar>({}, proportions, trait1_variance, trait2_variance, layout);
    if (!check_vector(actual,
                      oracle_bivariate_proportional<Scalar>(layout, proportions, trait1_variance,
                                                            trait2_variance),
                      tolerance, "bivariate proportional differs")) return false;

    // Regression: trait 2 genetic positions use trait 1's variance
    // (0.5 * 4 = 2), not trait 2's variance (0.5 * 9 = 4.5).
    if (!check_close(static_cast<double>(actual[4]), 0.5 * trait1_variance, tolerance,
                     "bivariate proportional trait 2 genetic value differs")) return false;
    if (!check_different(static_cast<double>(actual[4]), 0.5 * trait2_variance, 1.0,
                         "bivariate proportional trait 2 genetic used trait 2 variance")) {
        return false;
    }
    // Regression: trait 2's residual uses trait 2's variance
    // ((1 - 0.5) * 9 = 4.5), not trait 1's variance ((1 - 0.5) * 4 = 2).
    if (!check_close(static_cast<double>(actual[0]), 0.5 * trait2_variance, tolerance,
                     "bivariate proportional trait 2 residual value differs")) return false;
    if (!check_different(static_cast<double>(actual[0]), 0.5 * trait1_variance, 1.0,
                         "bivariate proportional trait 2 residual used trait 1 variance")) {
        return false;
    }
    // Trait 1's residual uses trait 1's variance: (1 - 0.25) * 4 = 3.
    if (!check_close(static_cast<double>(actual[2]), 0.75 * trait1_variance, tolerance,
                     "bivariate proportional trait 1 residual value differs")) return false;
    if (!check_different(static_cast<double>(actual[2]), 0.9 * trait1_variance, 0.3,
                         "bivariate proportional used the residual position's prior")) {
        return false;
    }
    // Covariance proportions are placed at the covariance positions and scaled
    // by sqrt(4 * 9) = 6.
    if (!check_close(static_cast<double>(actual[3]), 0.1 * 6.0, tolerance,
                     "bivariate proportional genetic covariance differs")) return false;
    if (!check_close(static_cast<double>(actual[1]), 0.2 * 6.0, tolerance,
                     "bivariate proportional residual covariance differs")) return false;
    if (!check_different(static_cast<double>(actual[3]), static_cast<double>(actual[1]), 0.3,
                         "bivariate proportional covariance placement is indistinguishable")) {
        return false;
    }

    // A bivariate layout without covariance components (legacy --reml-bivar-nocove)
    // still follows the bivariate proportional branch.
    const Layout no_covariance = bivariate_layout({0, 2}, {1, 3}, {});
    const std::vector<double> no_covariance_proportions{0.25, 0.5, 0.0, 0.0};
    const reml_initialization::Vector<Scalar> no_covariance_actual =
        initialize<Scalar>({}, no_covariance_proportions, trait1_variance, trait2_variance,
                           no_covariance);
    if (!check_vector(no_covariance_actual,
                      oracle_bivariate_proportional<Scalar>(no_covariance,
                                                            no_covariance_proportions,
                                                            trait1_variance, trait2_variance),
                      tolerance, "bivariate proportional without covariance differs")) return false;

    // Two GRMs: both traits' genetic prior sums are exactly 1.0, so both
    // residuals are zero and must not fail. Trait 2's two genetic positions
    // still use trait 1's variance.
    const Layout multi = bivariate_layout({0, 3, 6}, {1, 4, 7}, {2, 5, 8});
    std::vector<double> multi_proportions(9, 0.0);
    multi_proportions[0] = 0.4;
    multi_proportions[3] = 0.6;
    multi_proportions[1] = 0.2;
    multi_proportions[4] = 0.8;
    multi_proportions[2] = 0.05;
    multi_proportions[5] = 0.1;
    multi_proportions[8] = 0.15;
    const reml_initialization::Vector<Scalar> multi_actual =
        initialize<Scalar>({}, multi_proportions, trait1_variance, trait2_variance, multi);
    if (!check_vector(multi_actual,
                      oracle_bivariate_proportional<Scalar>(multi, multi_proportions,
                                                            trait1_variance, trait2_variance),
                      tolerance, "bivariate multi-GRM proportional differs")) return false;
    if (!check_close(static_cast<double>(multi_actual[6]), 0.0, tolerance,
                     "bivariate proportional trait 1 sum==1 boundary residual is not zero")) {
        return false;
    }
    if (!check_close(static_cast<double>(multi_actual[7]), 0.0, tolerance,
                     "bivariate proportional trait 2 sum==1 boundary residual is not zero")) {
        return false;
    }
    if (!check_close(static_cast<double>(multi_actual[1]), 0.2 * trait1_variance, tolerance,
                     "bivariate proportional first trait 2 genetic value differs")) return false;
    if (!check_close(static_cast<double>(multi_actual[4]), 0.8 * trait1_variance, tolerance,
                     "bivariate proportional second trait 2 genetic value differs")) return false;
    if (!check_different(static_cast<double>(multi_actual[4]), 0.8 * trait2_variance, 0.5,
                         "bivariate proportional multi-GRM trait 2 genetic used trait 2 variance")) {
        return false;
    }
    return true;
}

template <typename Scalar>
bool test_empty_versus_zero_priors(double tolerance) {
    const double variance = 4.0;

    // Empty absolute and proportional priors select the default.
    const reml_initialization::Vector<Scalar> defaulted =
        initialize<Scalar>({}, {}, variance, 0.0, univariate_layout(2));
    if (!check_vector(defaulted, oracle_univariate_default<Scalar>(variance, 2), tolerance,
                      "empty priors did not select the univariate default")) return false;

    // A non-empty proportional vector of zeros is not empty: genetic
    // components are zero and the residual absorbs the full variance.
    const reml_initialization::Vector<Scalar> proportional_zeros =
        initialize<Scalar>({}, {0.0}, variance, 0.0, univariate_layout(2));
    if (!check_vector(proportional_zeros,
                      oracle_univariate_proportional<Scalar>(variance, {0.0}, 2), tolerance,
                      "zero proportional prior did not select the proportional branch")) {
        return false;
    }
    if (!check_close(static_cast<double>(proportional_zeros[1]), variance, tolerance,
                     "zero proportional prior residual differs")) return false;

    // A non-empty full absolute vector of zeros sets every component to zero,
    // while a short absolute vector derives the residual.
    const reml_initialization::Vector<Scalar> absolute_zeros =
        initialize<Scalar>({0.0, 0.0}, {}, variance, 0.0, univariate_layout(2));
    if (!check_vector(absolute_zeros, oracle_univariate_absolute<Scalar>(variance, {0.0, 0.0}, 2),
                      tolerance, "zero full absolute prior differs")) return false;
    if (!check_close(static_cast<double>(absolute_zeros[1]), 0.0, tolerance,
                     "zero full absolute prior did not supply the residual")) return false;

    const reml_initialization::Vector<Scalar> absolute_short_zeros =
        initialize<Scalar>({0.0}, {}, variance, 0.0, univariate_layout(2));
    if (!check_vector(absolute_short_zeros,
                      oracle_univariate_absolute<Scalar>(variance, {0.0}, 2), tolerance,
                      "zero short absolute prior differs")) return false;
    if (!check_close(static_cast<double>(absolute_short_zeros[1]), variance, tolerance,
                     "zero short absolute prior did not derive the residual")) return false;

    // Non-empty absolute priors win even when they are all zero.
    const reml_initialization::Vector<Scalar> absolute_priority =
        initialize<Scalar>({0.0, 0.0}, {0.5, 0.5}, variance, 0.0, univariate_layout(2));
    if (!check_vector(absolute_priority,
                      oracle_univariate_absolute<Scalar>(variance, {0.0, 0.0}, 2),
                      tolerance, "zero absolute prior did not precede proportional priors")) {
        return false;
    }

    // Bivariate: zero proportional priors zero the genetic components and use
    // each trait's own variance for its residual.
    const Layout layout = bivariate_layout({5, 2}, {4, 0}, {3, 1});
    const std::vector<double> zeros(6, 0.0);
    const reml_initialization::Vector<Scalar> bivariate_zeros =
        initialize<Scalar>({}, zeros, 4.0, 9.0, layout);
    if (!check_vector(bivariate_zeros,
                      oracle_bivariate_proportional<Scalar>(layout, zeros, 4.0, 9.0),
                      tolerance, "bivariate zero proportional prior differs")) return false;
    if (!check_close(static_cast<double>(bivariate_zeros[2]), 4.0, tolerance,
                     "bivariate zero proportional trait 1 residual differs")) return false;
    if (!check_close(static_cast<double>(bivariate_zeros[0]), 9.0, tolerance,
                     "bivariate zero proportional trait 2 residual differs")) return false;

    // Bivariate zero absolute priors zero every position, including residuals.
    const reml_initialization::Vector<Scalar> bivariate_absolute_zeros =
        initialize<Scalar>(zeros, zeros, 4.0, 9.0, layout);
    if (!check_vector(bivariate_absolute_zeros,
                      oracle_bivariate_absolute<Scalar>(zeros, layout.component_count_), tolerance,
                      "bivariate zero absolute prior differs")) return false;
    return true;
}

template <typename Scalar>
bool run_all(double tolerance) {
    return test_univariate_default<Scalar>(tolerance) &&
           test_univariate_absolute<Scalar>(tolerance) &&
           test_univariate_proportional<Scalar>(tolerance) &&
           test_bivariate_default<Scalar>(tolerance) &&
           test_bivariate_default_scalar_precision<Scalar>() &&
           test_bivariate_absolute<Scalar>(tolerance) &&
           test_bivariate_proportional<Scalar>(tolerance) &&
           test_empty_versus_zero_priors<Scalar>(tolerance);
}

} // namespace

int main() {
    bool passed = true;
    if (!run_all<float>(2e-4)) {
        std::cerr << "float REML initialization checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<double>(1e-11)) {
        std::cerr << "double REML initialization checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
