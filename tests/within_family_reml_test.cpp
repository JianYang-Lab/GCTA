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
bool checkMatrix(const WithinFamilyREML::Matrix<Scalar>& actual,
                 const WithinFamilyREML::Matrix<Scalar>& expected,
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
bool testPrecision(double tolerance) {
    WithinFamilyREML::Matrix<Scalar> first(3, 3);
    first << 2.0, 0.5, 0.0, 0.5, 3.0, 0.25, 0.0, 0.25, 4.0;
    const std::vector<WithinFamilyREML::Matrix<Scalar>> dense{first};
    WithinFamilyREML::Components<Scalar> components;
    WithinFamilyREML::sparsify(dense, components, {0, 1}, 3);
    if (!check(components.size() == 2, "within-family sparse component count differs")) return false;
    if (!checkMatrix(WithinFamilyREML::Matrix<Scalar>(components[0]), first, tolerance,
                     "within-family sparse conversion") ||
        !checkMatrix(WithinFamilyREML::Matrix<Scalar>(components[1]),
                     WithinFamilyREML::Matrix<Scalar>(WithinFamilyREML::Matrix<Scalar>::Identity(3, 3)), tolerance,
                     "within-family identity component")) return false;

    WithinFamilyREML::Vector<Scalar> variance(1);
    variance[0] = 0.5;
    WithinFamilyREML::Matrix<Scalar> inverse;
    double logdet = 0.0;
    if (!check(WithinFamilyREML::invert({0}, components, 3, variance, inverse, logdet),
               "within-family single-component inversion failed")) return false;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            if (!check(std::abs(inverse(i, j) - (i == j ? 2.0 : 0.0)) < tolerance,
                       "within-family single-component inverse differs")) return false;
        }
    }
    if (!check(std::abs(logdet - 3.0 * std::log(0.5)) < tolerance,
               "within-family single-component logdet differs")) return false;

    WithinFamilyREML::Vector<Scalar> multiple(2);
    multiple << 0.5, 0.25;
    const WithinFamilyREML::Matrix<Scalar> total = 0.5 * first +
                                                   0.25 * WithinFamilyREML::Matrix<Scalar>::Identity(3, 3);
    const WithinFamilyREML::Matrix<Scalar> expected = total.inverse();
    const double expectedLogdet = std::log(total.determinant());
    if (!check(WithinFamilyREML::invert({0, 1}, components, 3, multiple, inverse, logdet),
               "within-family multi-component inversion failed") ||
        !checkMatrix(inverse, expected, tolerance, "within-family multi-component inverse") ||
        !check(std::abs(logdet - expectedLogdet) < tolerance,
               "within-family multi-component logdet differs")) return false;
    return true;
}

} // namespace

int main() {
    return testPrecision<float>(2e-5) && testPrecision<double>(1e-10) ? 0 : 1;
}
