#include "analysis/reml/REMLInversion.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
using Matrix = reml_inversion::Matrix<Scalar>;

template <typename Scalar>
using Vector = reml_inversion::Vector<Scalar>;

template <typename Scalar>
Matrix<Scalar> make_matrix(std::initializer_list<std::initializer_list<double>> rows) {
    const auto row_count = static_cast<int>(rows.size());
    const int column_count = row_count == 0 ? 0 : static_cast<int>(rows.begin()->size());
    Matrix<Scalar> result(row_count, column_count);
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double value : values) result(row, column++) = static_cast<Scalar>(value);
        row++;
    }
    return result;
}

template <typename Scalar>
bool check_matrix(const Matrix<Scalar>& actual, const Matrix<Scalar>& expected,
                  double tolerance, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            if (std::abs(static_cast<double>(actual(i, j)) -
                         static_cast<double>(expected(i, j))) >= tolerance) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actual(i, j) << " != " << expected(i, j) << std::endl;
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool check_matrix_relative(const Matrix<Scalar>& actual, const Matrix<Scalar>& expected,
                           double tolerance, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            const auto actual_value = static_cast<double>(actual(i, j));
            const auto expected_value = static_cast<double>(expected(i, j));
            const double scale = std::max(1.0, std::abs(expected_value));
            if (std::abs(actual_value - expected_value) > tolerance * scale) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actual(i, j) << " != " << expected(i, j) << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool check_close(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

template <typename Scalar>
bool test_single_component(double tolerance) {
    const int sample_count = 3;
    const std::vector<Matrix<Scalar>> components{
        Matrix<Scalar>::Zero(sample_count, sample_count),
        make_matrix<Scalar>({{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 2.0}})};
    Vector<Scalar> variance(1);
    variance[0] = static_cast<Scalar>(2.5);

    reml_inversion::Policy policy;
    policy.method_ = 5;
    policy.diagonal_adjustment_ = 2;
    policy.diagonal_multiplier_ = 0.37;

    Matrix<Scalar> inverse;
    double logdet = -123.0;
    if (!check(reml_inversion::invert_v(components, {1}, sample_count, variance, policy,
                                        inverse, logdet),
               "single-component shortcut failed")) return false;

    Matrix<Scalar> expected = Matrix<Scalar>::Zero(sample_count, sample_count);
    expected.diagonal() = Vector<Scalar>::Constant(
        sample_count, static_cast<Scalar>(1.0 / static_cast<double>(variance[0])));
    if (!check_matrix(inverse, expected, tolerance,
                      "single-component inverse bypasses the policy") ||
        !check_close(logdet, static_cast<double>(sample_count * std::log(variance[0])),
                     tolerance, "single-component logdet differs")) return false;
    return true;
}

template <typename Scalar>
bool test_non_contiguous_components(double tolerance) {
    const int sample_count = 3;
    const std::vector<Matrix<Scalar>> components{
        make_matrix<Scalar>({{4.0, 0.5, 0.0}, {0.5, 3.0, 0.25}, {0.0, 0.25, 2.0}}),
        make_matrix<Scalar>({{10.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 10.0}}),
        make_matrix<Scalar>({{1.0, 0.1, 0.0}, {0.1, 1.0, 0.0}, {0.0, 0.0, 0.5}})};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.75), static_cast<Scalar>(0.4);

    reml_inversion::Policy policy;
    policy.method_ = 0;

    Matrix<Scalar> inverse;
    double logdet = 0.0;
    if (!check(reml_inversion::invert_v(components, {0, 2}, sample_count, variance, policy,
                                        inverse, logdet),
               "non-contiguous component inversion failed")) return false;

    const Matrix<Scalar> total = components[0] * variance[0] +
                                 components[2] * variance[1];
    const Matrix<Scalar> expected = total.inverse();
    const double expected_logdet = std::log(std::abs(total.determinant()));
    if (!check_matrix(inverse, expected, tolerance,
                      "non-contiguous component inverse differs") ||
        !check_close(logdet, expected_logdet, tolerance,
                     "non-contiguous component logdet differs")) return false;
    return true;
}

template <typename Scalar>
bool test_singular_without_adjustment() {
    const int sample_count = 4;
    const std::vector<Matrix<Scalar>> components{
        Matrix<Scalar>::Ones(sample_count, sample_count),
        Matrix<Scalar>::Zero(sample_count, sample_count)};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(1.0), static_cast<Scalar>(1.0);

    reml_inversion::Policy policy;
    policy.method_ = 0;
    policy.diagonal_adjustment_ = 0;

    Matrix<Scalar> inverse;
    const double previous_logdet = 77.5;
    double logdet = previous_logdet;
    if (!check(!reml_inversion::invert_v(components, {0, 1}, sample_count, variance, policy,
                                         inverse, logdet),
               "singular matrix without adjustment was accepted")) return false;
    if (!check(logdet == previous_logdet,
               "singular matrix without adjustment changed the previous logdet")) return false;
    return true;
}

template <typename Scalar>
Matrix<Scalar> adjustment_fixture() {
    const int sample_count = 16;
    Matrix<Scalar> component = Matrix<Scalar>::Zero(sample_count, sample_count);
    const double diagonal[sample_count] = {
        -0.1, -0.2, 100.0, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20,
        1e-20, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20};
    for (int i = 0; i < sample_count; i++) {
        component(i, i) = static_cast<Scalar>(diagonal[i]);
    }
    return component;
}

template <typename Scalar>
bool test_diagonal_adjustment(double tolerance, double multiplier) {
    const int sample_count = 16;
    const Matrix<Scalar> component = adjustment_fixture<Scalar>();
    const std::vector<Matrix<Scalar>> components{
        component, Matrix<Scalar>::Zero(sample_count, sample_count)};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(1.0), static_cast<Scalar>(0.0);

    reml_inversion::Policy policy;
    policy.method_ = 0;
    policy.diagonal_adjustment_ = 1;
    policy.diagonal_multiplier_ = multiplier;

    Matrix<Scalar> inverse;
    double logdet = 0.0;
    if (!check(reml_inversion::invert_v(components, {0, 1}, sample_count, variance, policy,
                                        inverse, logdet),
               "diagonal adjustment inversion failed")) return false;

    Scalar mean = 0.0;
    for (int i = 0; i < sample_count; i++) mean += component(i, i);
    mean /= static_cast<Scalar>(sample_count);
    const double delta = static_cast<double>(mean) * multiplier;

    Matrix<Scalar> expected = Matrix<Scalar>::Zero(sample_count, sample_count);
    double expected_logdet = 0.0;
    for (int i = 0; i < sample_count; i++) {
        const double adjusted = static_cast<double>(component(i, i)) + delta;
        expected(i, i) = static_cast<Scalar>(1.0 / adjusted);
        expected_logdet += std::log(std::abs(adjusted));
    }
    if (!check_matrix_relative(inverse, expected, tolerance,
                               "diagonal adjustment inverse differs") ||
        !check_close(logdet, expected_logdet, tolerance,
                     "diagonal adjustment logdet differs")) return false;
    return true;
}

template <typename Scalar>
bool test_zero_multiplier() {
    const int sample_count = 16;
    const std::vector<Matrix<Scalar>> components{
        adjustment_fixture<Scalar>(), Matrix<Scalar>::Zero(sample_count, sample_count)};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(1.0), static_cast<Scalar>(0.0);

    reml_inversion::Policy policy;
    policy.method_ = 0;
    policy.diagonal_adjustment_ = 1;
    policy.diagonal_multiplier_ = 0.0;

    Matrix<Scalar> inverse;
    const double previous_logdet = 31.25;
    double logdet = previous_logdet;
    if (!check(!reml_inversion::invert_v(components, {0, 1}, sample_count, variance, policy,
                                         inverse, logdet),
               "zero multiplier adjusted a singular matrix")) return false;
    if (!check(logdet == previous_logdet,
               "zero multiplier changed the previous logdet")) return false;
    return true;
}

template <typename Scalar>
bool test_bend_fallback(double tolerance) {
    const int sample_count = 16;
    const Matrix<Scalar> component = adjustment_fixture<Scalar>();
    const std::vector<Matrix<Scalar>> components{
        component, Matrix<Scalar>::Zero(sample_count, sample_count)};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(1.0), static_cast<Scalar>(0.0);

    reml_inversion::Policy policy;
    policy.method_ = 0;
    policy.diagonal_adjustment_ = 2;
    policy.diagonal_multiplier_ = 0.05;

    Matrix<Scalar> inverse;
    const double previous_logdet = 456.75;
    double logdet = previous_logdet;
    if (!check(reml_inversion::invert_v(components, {0, 1}, sample_count, variance, policy,
                                        inverse, logdet),
               "bend fallback inversion failed")) return false;
    if (!check(logdet == previous_logdet,
               "bend fallback changed the previous logdet")) return false;

    // Closed-form bending of a diagonal matrix. SelfAdjointEigenSolver reports
    // eigenvalues in ascending order, so the last negative magnitude is the
    // largest negative value.
    const auto original_mean = static_cast<double>(component.diagonal().mean());
    double negative_sum = 0.0;
    double largest_negative = 0.0;
    bool have_negative = false;
    for (int i = 0; i < sample_count; i++) {
        const auto value = static_cast<double>(component(i, i));
        if (value >= 0.0) continue;
        negative_sum += value;
        largest_negative = have_negative ? std::max(largest_negative, value) : value;
        have_negative = true;
    }
    const double negative_magnitude = -largest_negative;
    const double weight = negative_sum * negative_sum / policy.diagonal_multiplier_ + 1.0;
    std::vector<double> bent(static_cast<size_t>(sample_count));
    double bent_mean = 0.0;
    for (int i = 0; i < sample_count; i++) {
        const auto value = static_cast<double>(component(i, i));
        if (value < 0.0) {
            bent[static_cast<size_t>(i)] = negative_magnitude *
                                           (negative_sum - value) * (negative_sum - value) / weight;
        } else {
            bent[static_cast<size_t>(i)] = value;
        }
        bent_mean += bent[static_cast<size_t>(i)];
    }
    bent_mean /= static_cast<double>(sample_count);

    Matrix<Scalar> expected = Matrix<Scalar>::Zero(sample_count, sample_count);
    for (int i = 0; i < sample_count; i++) {
        const double eigenvalue = bent[static_cast<size_t>(i)] * original_mean / bent_mean;
        expected(i, i) = static_cast<Scalar>(1.0 / eigenvalue);
    }
    return check_matrix_relative(inverse, expected, tolerance,
                                 "bend fallback reconstruction differs");
}

template <typename Scalar>
bool test_projection(const Matrix<Scalar>& covariates, const reml_inversion::Policy& policy,
                     double tolerance) {
    const Matrix<Scalar> inverse_v = make_matrix<Scalar>(
        {{4.0, 1.0, 0.5}, {1.0, 3.0, 0.25}, {0.5, 0.25, 2.0}});

    Matrix<Scalar> inverse_vx;
    Matrix<Scalar> inverse_xt_vx;
    Matrix<Scalar> projection;
    const double logdet = reml_inversion::invert_p(inverse_v, covariates, policy,
                                                   inverse_vx, inverse_xt_vx, projection);

    const Matrix<Scalar> expected_inverse_vx = inverse_v * covariates;
    const Matrix<Scalar> expected_inverse_xt_vx = covariates.transpose() * expected_inverse_vx;
    const Matrix<Scalar> expected_inverse_xt_vx_inverse = expected_inverse_xt_vx.inverse();
    const Matrix<Scalar> expected_projection = inverse_v -
                                               expected_inverse_vx * expected_inverse_xt_vx_inverse * expected_inverse_vx.transpose();
    const double expected_logdet = std::log(std::abs(expected_inverse_xt_vx.determinant()));

    if (!check_matrix(inverse_vx, expected_inverse_vx, tolerance,
                      "inverseV * covariates differs") ||
        !check_matrix(inverse_xt_vx, expected_inverse_xt_vx_inverse, tolerance,
                      "inverse XtVX differs") ||
        !check_matrix(projection, expected_projection, tolerance,
                      "projection differs") ||
        !check_close(logdet, expected_logdet, tolerance,
                     "projection logdet differs")) return false;

    const Matrix<Scalar> variance = inverse_v.inverse();
    const Matrix<Scalar> projected = projection * variance * projection;
    const Matrix<Scalar> projected_covariates = projection * covariates;
    const Matrix<Scalar> zero = Matrix<Scalar>::Zero(projection.rows(), covariates.cols());
    if (!check_matrix(projected, projection, tolerance,
                      "projection is not idempotent in the V metric") ||
        !check_matrix(projected_covariates, zero, tolerance,
                      "projection does not annihilate covariates")) return false;
    return true;
}

template <typename Scalar>
bool test_projections(double tolerance) {
    const Matrix<Scalar> one_covariate = make_matrix<Scalar>({{1.0}, {2.0}, {-1.0}});
    reml_inversion::Policy policy;
    if (!test_projection(one_covariate, policy, tolerance)) return false;

    const Matrix<Scalar> two_covariates =
        make_matrix<Scalar>({{1.0, 0.0}, {1.0, 1.0}, {1.0, -1.0}});
    policy.method_ = 2;
    policy.diagonal_adjustment_ = 2;
    policy.diagonal_multiplier_ = 0.37;
    return test_projection(two_covariates, policy, tolerance);
}

template <typename Scalar>
bool run_all(double tolerance) {
    return test_single_component<Scalar>(tolerance) &&
           test_non_contiguous_components<Scalar>(tolerance) &&
           test_singular_without_adjustment<Scalar>() &&
           test_diagonal_adjustment<Scalar>(tolerance, 0.05) &&
           test_diagonal_adjustment<Scalar>(tolerance, 0.01) &&
           test_zero_multiplier<Scalar>() &&
           test_bend_fallback<Scalar>(tolerance) &&
           test_projections<Scalar>(tolerance);
}

// A CUDA run leaves the device in exactly one step: a V that is not positive
// definite is inverted with LU on the CPU. That step must reach the log, and
// the CPU backend has nothing to report.
bool check_lu_fallback_note() {
    const std::filesystem::path log_path = std::filesystem::temp_directory_path() / "gcta_reml_lu_fallback_note.log";
    std::filesystem::remove(log_path);
    LOGGER.open(log_path.string());
    reml_inversion::note_lu_fallback(gcta_linalg::ExecutionContext{});
    gcta_linalg::ExecutionContext cuda_context;
    cuda_context.backend = gcta_linalg::BackendKind::Cuda;
    reml_inversion::note_lu_fallback(cuda_context);
    LOGGER.close();
    std::ifstream stream(log_path);
    const std::string contents((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
    std::filesystem::remove(log_path);
    const std::string note = "the CUDA backend inverts V with Cholesky only, so this LU inversion runs on the CPU.";
    const auto first = contents.find(note);
    return check(first != std::string::npos, "LU fallback note is missing for the CUDA backend") &&
           check(contents.find(note, first + 1) == std::string::npos, "LU fallback note count differs");
}

} // namespace

int main() {
    bool passed = true;
    if (!run_all<float>(2e-4)) {
        std::cerr << "float REML inversion checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<double>(1e-11)) {
        std::cerr << "double REML inversion checks failed" << std::endl;
        passed = false;
    }
    // Opens and closes the shared log, so it runs after every other check.
    if (!check_lu_fallback_note()) passed = false;
    return passed ? 0 : 1;
}
