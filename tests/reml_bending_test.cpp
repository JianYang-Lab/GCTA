#include "analysis/reml/REMLBending.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
using Vector = reml_bending::Vector<Scalar>;

template <typename Scalar>
Vector<Scalar> make_vector(std::initializer_list<double> values) {
    Vector<Scalar> result(static_cast<Eigen::Index>(values.size()));
    Eigen::Index index = 0;
    for (double value : values) result[index++] = static_cast<Scalar>(value);
    return result;
}

template <typename Scalar>
bool bitwise_equal(const Vector<Scalar>& left, const Vector<Scalar>& right) {
    return left.size() == right.size() &&
           std::memcmp(left.data(), right.data(),
                       sizeof(Scalar) * static_cast<size_t>(left.size())) == 0;
}

template <typename Scalar>
double max_difference(const Vector<Scalar>& actual, const std::vector<double>& expected) {
    double difference = 0.0;
    for (Eigen::Index i = 0; i < actual.size(); i++) {
        difference = std::max(difference,
                              std::abs(static_cast<double>(actual[i]) - expected[static_cast<size_t>(i)]));
    }
    return difference;
}

template <typename Scalar>
double max_difference(const Vector<Scalar>& left, const Vector<Scalar>& right) {
    double difference = 0.0;
    for (Eigen::Index i = 0; i < left.size(); i++) {
        difference = std::max(difference,
                              std::abs(static_cast<double>(left[i]) - static_cast<double>(right[i])));
    }
    return difference;
}

// Closed-form oracle written independently of the implementation. With
// accumulate set, lastNegative accumulates the magnitudes (the wrong behaviour); the
// implementation overwrites lastNegative with the last negative magnitude.
std::vector<double> expected_bend(const std::vector<double>& seed, double diagonal_scale,
                                  bool accumulate) {
    double eval_mean = 0.0;
    for (double value : seed) eval_mean += value;
    eval_mean /= static_cast<double>(seed.size());

    double negative_sum = 0.0, last_negative = 0.0;
    for (double value : seed) {
        if (value >= 0.0) continue;
        negative_sum += value;
        last_negative = accumulate ? last_negative - value : -value;
    }
    const double bend_weight = negative_sum * negative_sum / diagonal_scale + 1.0;

    std::vector<double> result = seed;
    for (double& value : result) {
        if (value >= 0.0) continue;
        value = last_negative * (negative_sum - value) * (negative_sum - value) / bend_weight;
    }

    double bent_mean = 0.0;
    for (double value : result) bent_mean += value;
    bent_mean /= static_cast<double>(result.size());
    for (double& value : result) value *= eval_mean / bent_mean;
    return result;
}

template <typename Scalar>
Scalar next_up(Scalar value) {
    return std::nextafter(value, std::numeric_limits<Scalar>::infinity());
}

template <typename Scalar>
Scalar next_down(Scalar value) {
    return std::nextafter(value, -std::numeric_limits<Scalar>::infinity());
}

template <typename Scalar>
bool test_no_bend() {
    const Vector<Scalar> original = make_vector<Scalar>({0.5, 2.0, 1e-5});
    Vector<Scalar> eval = original;
    if (!check(!reml_bending::bend_eigenvalues(eval, 0.05),
               "positive-definite spectrum was reported as bent")) return false;
    return check(bitwise_equal(eval, original), "positive-definite spectrum changed");
}

template <typename Scalar>
bool test_threshold() {
    const double threshold = 1e-6;
    const auto literal = static_cast<Scalar>(threshold);

    // The comparison uses the double literal 1e-6. A float value equal to
    // 1e-6 is already above that threshold, so only the double instantiation
    // can exercise exact equality; the largest Scalar not above the threshold
    // is used below for both precision modes.
    {
        Vector<Scalar> eval = make_vector<Scalar>({static_cast<double>(literal), 2.0});
        const Vector<Scalar> original = eval;
        const bool expected = !(static_cast<double>(literal) > threshold);
        if (!check(reml_bending::bend_eigenvalues(eval, 0.05) == expected,
                   "value equal to 1e-6 was classified incorrectly")) return false;
        if (expected && !check(bitwise_equal(eval, original),
                               "threshold-only bend changed the spectrum")) return false;
    }

    Scalar at_threshold = literal;
    if (static_cast<double>(at_threshold) > threshold) at_threshold = next_down(at_threshold);

    {
        Vector<Scalar> eval = make_vector<Scalar>({static_cast<double>(at_threshold), 2.0});
        const Vector<Scalar> original = eval;
        if (!check(reml_bending::bend_eigenvalues(eval, 0.05),
                   "largest minimum not above 1e-6 was not bent") ||
            !check(bitwise_equal(eval, original),
                   "bend without negatives changed the spectrum")) return false;
    }

    {
        Vector<Scalar> eval = make_vector<Scalar>({static_cast<double>(next_down(at_threshold)), 2.0});
        if (!check(reml_bending::bend_eigenvalues(eval, 0.05),
                   "minimum below 1e-6 was not bent")) return false;
    }

    {
        Vector<Scalar> eval = make_vector<Scalar>({static_cast<double>(next_up(at_threshold)), 2.0});
        const Vector<Scalar> original = eval;
        if (!check(!reml_bending::bend_eigenvalues(eval, 0.05),
                   "minimum above 1e-6 was bent") ||
            !check(bitwise_equal(eval, original), "rejected spectrum changed")) return false;
    }
    return true;
}

template <typename Scalar>
bool test_zero_without_negatives() {
    const Vector<Scalar> original = make_vector<Scalar>({0.0, 0.5, 2.0});
    Vector<Scalar> eval = original;
    if (!check(reml_bending::bend_eigenvalues(eval, 0.05),
               "zero minimum without negatives was not bent")) return false;
    return check(bitwise_equal(eval, original), "zero minimum without negatives changed");
}

template <typename Scalar>
bool test_mixed(double tolerance, double diagonal_scale) {
    const std::vector<double> seed{-1.0, -0.25, -3.0, 0.5};
    Vector<Scalar> eval = make_vector<Scalar>({-1.0, -0.25, -3.0, 0.5});
    if (!check(reml_bending::bend_eigenvalues(eval, diagonal_scale),
               "mixed spectrum was not bent")) return false;

    const std::vector<double> expected = expected_bend(seed, diagonal_scale, false);
    if (!check(max_difference(eval, expected) < tolerance,
               "mixed spectrum differs from the closed-form result")) return false;

    const std::vector<double> accumulated = expected_bend(seed, diagonal_scale, true);
    if (!check(max_difference(eval, accumulated) > tolerance,
               "mixed spectrum does not distinguish P overwrite from accumulation") ||
        !check(max_difference(eval, expected) < max_difference(eval, accumulated),
               "mixed spectrum is not closer to overwrite P than accumulated P")) return false;

    double original_mean = 0.0;
    for (double value : seed) original_mean += value;
    original_mean /= static_cast<double>(seed.size());
    double actual_mean = 0.0;
    for (Eigen::Index i = 0; i < eval.size(); i++) actual_mean += static_cast<double>(eval[i]);
    actual_mean /= static_cast<double>(eval.size());
    return check(std::abs(actual_mean - original_mean) < tolerance, "mean was not preserved");
}

template <typename Scalar>
bool test_scale_sensitivity(double tolerance) {
    Vector<Scalar> narrow = make_vector<Scalar>({-1.0, -0.25, -3.0, 0.5});
    Vector<Scalar> wide = make_vector<Scalar>({-1.0, -0.25, -3.0, 0.5});
    if (!check(reml_bending::bend_eigenvalues(narrow, 0.01),
               "mixed spectrum at diagonal scale 0.01 was not bent") ||
        !check(reml_bending::bend_eigenvalues(wide, 0.05),
               "mixed spectrum at diagonal scale 0.05 was not bent")) return false;
    return check(max_difference(narrow, wide) > tolerance,
                 "diagonal scale is not reflected in the bent spectrum");
}

template <typename Scalar>
bool run_all(double tolerance) {
    return test_no_bend<Scalar>() &&
           test_threshold<Scalar>() &&
           test_zero_without_negatives<Scalar>() &&
           test_mixed<Scalar>(tolerance, 0.01) &&
           test_mixed<Scalar>(tolerance, 0.05) &&
           test_scale_sensitivity<Scalar>(tolerance);
}

} // namespace

int main() {
    bool passed = true;
    if (!run_all<float>(2e-5)) {
        std::cerr << "float REML bending checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<double>(1e-10)) {
        std::cerr << "double REML bending checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
