#include "analysis/reml/WithinFamilyREML.h"

#include <Eigen/Dense>

#include <cmath>
#include <iostream>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
bool check_matrix(const within_family_reml::Matrix<Scalar>& actual,
                  const within_family_reml::Matrix<Scalar>& expected,
                  double tolerance, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "within-family matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            if (std::abs(actual(i, j) - expected(i, j)) >= tolerance) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actual(i, j) << " != " << expected(i, j) << std::endl;
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool test_precision(double tolerance) {
    within_family_reml::Matrix<Scalar> first(3, 3);
    first << 2.0, 0.5, 0.0, 0.5, 3.0, 0.25, 0.0, 0.25, 4.0;
    const std::vector<within_family_reml::Matrix<Scalar>> dense{first};
    within_family_reml::Components<Scalar> components;
    within_family_reml::sparsify(dense, components, {0, 1}, 3);
    if (!check(components.size() == 2, "within-family sparse component count differs")) return false;
    if (!check_matrix(within_family_reml::Matrix<Scalar>(components[0]), first, tolerance,
                      "within-family sparse conversion") ||
        !check_matrix(within_family_reml::Matrix<Scalar>(components[1]),
                      within_family_reml::Matrix<Scalar>(within_family_reml::Matrix<Scalar>::Identity(3, 3)), tolerance,
                      "within-family identity component")) return false;

    within_family_reml::Vector<Scalar> variance(1);
    variance[0] = 0.5;
    within_family_reml::Matrix<Scalar> inverse;
    double logdet = 0.0;
    if (!check(within_family_reml::invert({0}, components, 3, variance, inverse, logdet),
               "within-family single-component inversion failed")) return false;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            if (!check(std::abs(inverse(i, j) - (i == j ? 2.0 : 0.0)) < tolerance,
                       "within-family single-component inverse differs")) return false;
        }
    }
    if (!check(std::abs(logdet - 3.0 * std::log(0.5)) < tolerance,
               "within-family single-component logdet differs")) return false;

    within_family_reml::Vector<Scalar> multiple(2);
    multiple << 0.5, 0.25;
    const within_family_reml::Matrix<Scalar> total = 0.5 * first +
                                                     0.25 * within_family_reml::Matrix<Scalar>::Identity(3, 3);
    const within_family_reml::Matrix<Scalar> expected = total.inverse();
    const double expected_logdet = std::log(total.determinant());
    if (!check(within_family_reml::invert({0, 1}, components, 3, multiple, inverse, logdet),
               "within-family multi-component inversion failed") ||
        !check_matrix(inverse, expected, tolerance, "within-family multi-component inverse") ||
        !check(std::abs(logdet - expected_logdet) < tolerance,
               "within-family multi-component logdet differs")) return false;
    return true;
}

} // namespace

int main() {
    return test_precision<float>(2e-5) && test_precision<double>(1e-10) ? 0 : 1;
}
