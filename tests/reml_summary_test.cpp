#include "analysis/reml/REMLSummary.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <iostream>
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

template <typename Scalar>
using Matrix = reml_summary::Matrix<Scalar>;

template <typename Scalar>
using Vector = reml_summary::Vector<Scalar>;

template <typename Scalar>
Matrix<Scalar> make_matrix(std::initializer_list<std::initializer_list<double>> rows) {
    const auto row_count = static_cast<int>(rows.size());
    const int column_count = row_count == 0 ? 0 : static_cast<int>(rows.begin()->size());
    Matrix<Scalar> result(row_count, column_count);
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double entry : values) result(row, column++) = static_cast<Scalar>(entry);
        row++;
    }
    return result;
}

template <typename Scalar>
std::vector<double> values_of(const Vector<Scalar>& vector) {
    std::vector<double> values(static_cast<size_t>(vector.size()));
    const int num_values = static_cast<int>(vector.size());
    for (int i = 0; i < num_values; i++) {
        values[static_cast<size_t>(i)] = static_cast<double>(vector[i]);
    }
    return values;
}

double sum_values(const std::vector<double>& values, const std::vector<int>& positions) {
    double result = 0.0;
    for (int position : positions) result += values[static_cast<size_t>(position)];
    return result;
}

// J^T H J for an explicitly assembled gradient J.
template <typename Scalar>
double quadratic_form(const Matrix<Scalar>& information,
                      const std::vector<double>& gradient) {
    double result = 0.0;
    const auto size = static_cast<int>(gradient.size());
    for (int i = 0; i < size; i++) {
        for (int j = 0; j < size; j++) {
            result += gradient[static_cast<size_t>(i)] *
                      static_cast<double>(information(i, j)) *
                      gradient[static_cast<size_t>(j)];
        }
    }
    return result;
}

std::vector<double> total_gradient(int size, const std::vector<int>& positions) {
    std::vector<double> gradient(static_cast<size_t>(size), 0.0);
    for (int position : positions) gradient[static_cast<size_t>(position)] = 1.0;
    return gradient;
}

// Gradient of sum(numerator) / sum(denominator), assembled from the ratio
// rather than from the legacy sampling-variance expression.
std::vector<double> ratio_gradient(const std::vector<double>& values,
                                   const std::vector<int>& denominator,
                                   const std::vector<int>& numerator) {
    const double total = sum_values(values, denominator);
    const double part = sum_values(values, numerator);
    std::vector<double> gradient(values.size(), 0.0);
    for (int position : denominator) {
        gradient[static_cast<size_t>(position)] = -part / (total * total);
    }
    for (int position : numerator) {
        gradient[static_cast<size_t>(position)] += 1.0 / total;
    }
    return gradient;
}

template <typename Scalar>
bool test_univariate(double tolerance) {
    Vector<Scalar> varcmp(3);
    varcmp << static_cast<Scalar>(0.4), static_cast<Scalar>(0.1),
        static_cast<Scalar>(0.5);
    // Symmetric H chosen so the independent Jacobian forms match the design
    // targets: VarVp=0.038, Var(hsq0)=0.00728, Var(hsq1)=0.00298, Var(sum)=0.0095.
    const Matrix<Scalar> information = make_matrix<Scalar>(
        {{0.014, 0.002, 0.0}, {0.002, 0.00375, 0.0}, {0.0, 0.0, 0.01625}});

    reml_summary::VarianceLayout layout;
    layout.trait1_ = {0, 1, 2};

    const std::vector<double> values = values_of(varcmp);
    const std::vector<int> all{0, 1, 2};
    const reml_summary::VpEstimates vp =
        reml_summary::calculate_vp(varcmp, information, layout);

    if (!check(vp.trait2_.estimate_ == 0.0 && vp.trait2_.sampling_variance_ == 0.0,
               "univariate trait2 is not exactly {0, 0}")) return false;

    if (!check_close(vp.trait1_.estimate_, 1.0, tolerance,
                     "univariate Vp estimate differs") ||
        !check_close(vp.trait1_.sampling_variance_,
                     quadratic_form(information, total_gradient(3, all)),
                     tolerance, "univariate Vp Jacobian variance differs") ||
        !check_close(vp.trait1_.sampling_variance_, 0.038, tolerance,
                     "univariate VarVp differs from the design")) return false;

    const reml_summary::Estimate hsq0 =
        reml_summary::calculate_hsq(varcmp, information, layout, vp, 0);
    if (!check_close(hsq0.estimate_, 0.4, tolerance,
                     "univariate hsq0 estimate differs") ||
        !check_close(hsq0.sampling_variance_,
                     quadratic_form(information, ratio_gradient(values, all, {0})),
                     tolerance, "univariate hsq0 Jacobian variance differs") ||
        !check_close(hsq0.sampling_variance_, 0.00728, tolerance,
                     "univariate hsq0 variance differs from the design")) return false;

    const reml_summary::Estimate hsq1 =
        reml_summary::calculate_hsq(varcmp, information, layout, vp, 1);
    if (!check_close(hsq1.estimate_, 0.1, tolerance,
                     "univariate hsq1 estimate differs") ||
        !check_close(hsq1.sampling_variance_,
                     quadratic_form(information, ratio_gradient(values, all, {1})),
                     tolerance, "univariate hsq1 Jacobian variance differs") ||
        !check_close(hsq1.sampling_variance_, 0.00298, tolerance,
                     "univariate hsq1 variance differs from the design")) return false;

    const reml_summary::Estimate sum =
        reml_summary::calculate_sum_hsq(varcmp, information, layout, vp);
    if (!check_close(sum.estimate_, 0.5, tolerance,
                     "univariate summed hsq estimate differs") ||
        !check_close(sum.sampling_variance_,
                     quadratic_form(information, ratio_gradient(values, all, {0, 1})),
                     tolerance, "univariate summed hsq Jacobian variance differs") ||
        !check_close(sum.sampling_variance_, 0.0095, tolerance,
                     "univariate summed hsq variance differs from the design")) return false;

    return true;
}

int component_block(int component, const std::vector<int>& trait1,
                    const std::vector<int>& trait2,
                    const std::vector<int>& covariance) {
    for (int position : trait1) {
        if (position == component) return 0;
    }
    for (int position : trait2) {
        if (position == component) return 1;
    }
    for (int position : covariance) {
        if (position == component) return 2;
    }
    return -1;
}

template <typename Scalar>
bool test_bivariate(double tolerance) {
    Vector<Scalar> varcmp(9);
    varcmp << static_cast<Scalar>(0.5), static_cast<Scalar>(0.4),
        static_cast<Scalar>(0.05), static_cast<Scalar>(0.25),
        static_cast<Scalar>(0.2), static_cast<Scalar>(0.02),
        static_cast<Scalar>(0.15), static_cast<Scalar>(0.15),
        static_cast<Scalar>(0.01);

    const std::vector<int> trait1{0, 3, 6};
    const std::vector<int> trait2{1, 4, 7};
    const std::vector<int> covariance{2, 5, 8};

    Matrix<Scalar> information = Matrix<Scalar>::Zero(9, 9);
    // Within-trait blocks give Vp variances of 0.048 and 0.051; cross-trait and
    // covariance blocks are deliberately non-zero to prove they never enter.
    for (int i : trait1) {
        for (int j : trait1) {
            information(i, j) = static_cast<Scalar>(i == j ? 0.012 : 0.002);
        }
    }
    for (int i : trait2) {
        for (int j : trait2) {
            information(i, j) = static_cast<Scalar>(i == j ? 0.012 : 0.0025);
        }
    }
    for (int i : covariance) {
        for (int j : covariance) {
            information(i, j) = static_cast<Scalar>(i == j ? 0.03 : -0.004);
        }
    }
    for (int i : trait1) {
        for (int j : trait2) {
            information(i, j) = static_cast<Scalar>(0.003);
            information(j, i) = static_cast<Scalar>(0.003);
        }
    }
    for (int i : covariance) {
        for (int j : trait1) {
            information(i, j) = static_cast<Scalar>(0.003);
            information(j, i) = static_cast<Scalar>(0.003);
        }
        for (int j : trait2) {
            information(i, j) = static_cast<Scalar>(0.003);
            information(j, i) = static_cast<Scalar>(0.003);
        }
    }

    reml_summary::VarianceLayout layout;
    layout.trait1_ = trait1;
    layout.trait2_ = trait2;

    const std::vector<double> values = values_of(varcmp);
    const reml_summary::VpEstimates vp =
        reml_summary::calculate_vp(varcmp, information, layout);

    if (!check_close(vp.trait1_.estimate_, 0.9, tolerance,
                     "bivariate Vp1 estimate differs") ||
        !check_close(vp.trait1_.sampling_variance_,
                     quadratic_form(information, total_gradient(9, trait1)),
                     tolerance, "bivariate Vp1 Jacobian variance differs") ||
        !check_close(vp.trait1_.sampling_variance_, 0.048, tolerance,
                     "bivariate Vp1 variance differs from the design") ||
        !check_close(vp.trait2_.estimate_, 0.75, tolerance,
                     "bivariate Vp2 estimate differs") ||
        !check_close(vp.trait2_.sampling_variance_,
                     quadratic_form(information, total_gradient(9, trait2)),
                     tolerance, "bivariate Vp2 Jacobian variance differs") ||
        !check_close(vp.trait2_.sampling_variance_, 0.051, tolerance,
                     "bivariate Vp2 variance differs from the design")) return false;

    for (int component : trait1) {
        const reml_summary::Estimate estimate =
            reml_summary::calculate_hsq(varcmp, information, layout, vp, component);
        const double expected = values[static_cast<size_t>(component)] /
                                sum_values(values, trait1);
        if (!check_close(estimate.estimate_, expected, tolerance,
                         "bivariate trait1 ratio differs") ||
            !check_close(estimate.sampling_variance_,
                         quadratic_form(information,
                                        ratio_gradient(values, trait1, {component})),
                         tolerance, "bivariate trait1 Jacobian variance differs")) {
            return false;
        }
    }

    for (int component : trait2) {
        const reml_summary::Estimate estimate =
            reml_summary::calculate_hsq(varcmp, information, layout, vp, component);
        const double expected = values[static_cast<size_t>(component)] /
                                sum_values(values, trait2);
        if (!check_close(estimate.estimate_, expected, tolerance,
                         "bivariate trait2 ratio differs") ||
            !check_close(estimate.sampling_variance_,
                         quadratic_form(information,
                                        ratio_gradient(values, trait2, {component})),
                         tolerance, "bivariate trait2 Jacobian variance differs")) {
            return false;
        }
    }

    for (int component : covariance) {
        const reml_summary::Estimate estimate =
            reml_summary::calculate_hsq(varcmp, information, layout, vp, component);
        if (!check(estimate.estimate_ == -2.0 && estimate.sampling_variance_ == -2.0,
                   "bivariate covariance component did not return exactly -2")) {
            return false;
        }
    }

    // Replacing every cross-trait and covariance entry of Hi, including the
    // covariance block itself, must leave both Vp estimates and every trait
    // ratio untouched.
    Matrix<Scalar> perturbed = information;
    for (int i = 0; i < 9; i++) {
        for (int j = 0; j < 9; j++) {
            const int block1 = component_block(i, trait1, trait2, covariance);
            const int block2 = component_block(j, trait1, trait2, covariance);
            const bool same_trait_block =
                (block1 == 0 && block2 == 0) || (block1 == 1 && block2 == 1);
            if (!same_trait_block) {
                perturbed(i, j) = static_cast<Scalar>(1000.0 + 10.0 * i + j);
            }
        }
    }

    const reml_summary::VpEstimates perturbed_vp =
        reml_summary::calculate_vp(varcmp, perturbed, layout);
    if (!check(perturbed_vp.trait1_.estimate_ == vp.trait1_.estimate_ &&
                   perturbed_vp.trait1_.sampling_variance_ == vp.trait1_.sampling_variance_ &&
                   perturbed_vp.trait2_.estimate_ == vp.trait2_.estimate_ &&
                   perturbed_vp.trait2_.sampling_variance_ == vp.trait2_.sampling_variance_,
               "cross-trait or covariance Hi entries changed a Vp estimate")) {
        return false;
    }

    for (int component : trait1) {
        const reml_summary::Estimate expected =
            reml_summary::calculate_hsq(varcmp, information, layout, vp, component);
        const reml_summary::Estimate actual =
            reml_summary::calculate_hsq(varcmp, perturbed, layout, vp, component);
        if (!check(actual.estimate_ == expected.estimate_ &&
                       actual.sampling_variance_ == expected.sampling_variance_,
                   "cross-trait or covariance Hi entries changed a trait1 ratio")) {
            return false;
        }
    }
    for (int component : trait2) {
        const reml_summary::Estimate expected =
            reml_summary::calculate_hsq(varcmp, information, layout, vp, component);
        const reml_summary::Estimate actual =
            reml_summary::calculate_hsq(varcmp, perturbed, layout, vp, component);
        if (!check(actual.estimate_ == expected.estimate_ &&
                       actual.sampling_variance_ == expected.sampling_variance_,
                   "cross-trait or covariance Hi entries changed a trait2 ratio")) {
            return false;
        }
    }

    return true;
}

template <typename Scalar>
bool run_all(double tolerance) {
    return test_univariate<Scalar>(tolerance) &&
           test_bivariate<Scalar>(tolerance);
}

} // namespace

int main() {
    bool passed = true;
    if (!run_all<float>(1e-5)) {
        std::cerr << "float REML summary checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<double>(1e-12)) {
        std::cerr << "double REML summary checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
