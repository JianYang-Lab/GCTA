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

bool checkClose(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

template <typename Scalar>
using Matrix = REMLSummary::Matrix<Scalar>;

template <typename Scalar>
using Vector = REMLSummary::Vector<Scalar>;

template <typename Scalar>
Matrix<Scalar> makeMatrix(std::initializer_list<std::initializer_list<double>> rows) {
    const auto rowCount = static_cast<int>(rows.size());
    const int columnCount = rowCount == 0 ? 0 : static_cast<int>(rows.begin()->size());
    Matrix<Scalar> result(rowCount, columnCount);
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double entry : values) result(row, column++) = static_cast<Scalar>(entry);
        row++;
    }
    return result;
}

template <typename Scalar>
std::vector<double> valuesOf(const Vector<Scalar>& vector) {
    std::vector<double> values(static_cast<size_t>(vector.size()));
    const int numValues = static_cast<int>(vector.size());
    for (int i = 0; i < numValues; i++) {
        values[static_cast<size_t>(i)] = static_cast<double>(vector[i]);
    }
    return values;
}

double sumValues(const std::vector<double>& values, const std::vector<int>& positions) {
    double result = 0.0;
    for (int position : positions) result += values[static_cast<size_t>(position)];
    return result;
}

// J^T H J for an explicitly assembled gradient J.
template <typename Scalar>
double quadraticForm(const Matrix<Scalar>& information,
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

std::vector<double> totalGradient(int size, const std::vector<int>& positions) {
    std::vector<double> gradient(static_cast<size_t>(size), 0.0);
    for (int position : positions) gradient[static_cast<size_t>(position)] = 1.0;
    return gradient;
}

// Gradient of sum(numerator) / sum(denominator), assembled from the ratio
// rather than from the legacy sampling-variance expression.
std::vector<double> ratioGradient(const std::vector<double>& values,
                                  const std::vector<int>& denominator,
                                  const std::vector<int>& numerator) {
    const double total = sumValues(values, denominator);
    const double part = sumValues(values, numerator);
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
bool testUnivariate(double tolerance) {
    Vector<Scalar> varcmp(3);
    varcmp << static_cast<Scalar>(0.4), static_cast<Scalar>(0.1),
        static_cast<Scalar>(0.5);
    // Symmetric H chosen so the independent Jacobian forms match the design
    // targets: VarVp=0.038, Var(hsq0)=0.00728, Var(hsq1)=0.00298, Var(sum)=0.0095.
    const Matrix<Scalar> information = makeMatrix<Scalar>(
        {{0.014, 0.002, 0.0}, {0.002, 0.00375, 0.0}, {0.0, 0.0, 0.01625}});

    REMLSummary::VarianceLayout layout;
    layout.trait1 = {0, 1, 2};

    const std::vector<double> values = valuesOf(varcmp);
    const std::vector<int> all{0, 1, 2};
    const REMLSummary::VpEstimates vp =
        REMLSummary::calculateVp(varcmp, information, layout);

    if (!check(vp.trait2.estimate == 0.0 && vp.trait2.samplingVariance == 0.0,
               "univariate trait2 is not exactly {0, 0}")) return false;

    if (!checkClose(vp.trait1.estimate, 1.0, tolerance,
                    "univariate Vp estimate differs") ||
        !checkClose(vp.trait1.samplingVariance,
                    quadraticForm(information, totalGradient(3, all)),
                    tolerance, "univariate Vp Jacobian variance differs") ||
        !checkClose(vp.trait1.samplingVariance, 0.038, tolerance,
                    "univariate VarVp differs from the design")) return false;

    const REMLSummary::Estimate hsq0 =
        REMLSummary::calculateHsq(varcmp, information, layout, vp, 0);
    if (!checkClose(hsq0.estimate, 0.4, tolerance,
                    "univariate hsq0 estimate differs") ||
        !checkClose(hsq0.samplingVariance,
                    quadraticForm(information, ratioGradient(values, all, {0})),
                    tolerance, "univariate hsq0 Jacobian variance differs") ||
        !checkClose(hsq0.samplingVariance, 0.00728, tolerance,
                    "univariate hsq0 variance differs from the design")) return false;

    const REMLSummary::Estimate hsq1 =
        REMLSummary::calculateHsq(varcmp, information, layout, vp, 1);
    if (!checkClose(hsq1.estimate, 0.1, tolerance,
                    "univariate hsq1 estimate differs") ||
        !checkClose(hsq1.samplingVariance,
                    quadraticForm(information, ratioGradient(values, all, {1})),
                    tolerance, "univariate hsq1 Jacobian variance differs") ||
        !checkClose(hsq1.samplingVariance, 0.00298, tolerance,
                    "univariate hsq1 variance differs from the design")) return false;

    const REMLSummary::Estimate sum =
        REMLSummary::calculateSumHsq(varcmp, information, layout, vp);
    if (!checkClose(sum.estimate, 0.5, tolerance,
                    "univariate summed hsq estimate differs") ||
        !checkClose(sum.samplingVariance,
                    quadraticForm(information, ratioGradient(values, all, {0, 1})),
                    tolerance, "univariate summed hsq Jacobian variance differs") ||
        !checkClose(sum.samplingVariance, 0.0095, tolerance,
                    "univariate summed hsq variance differs from the design")) return false;

    return true;
}

int componentBlock(int component, const std::vector<int>& trait1,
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
bool testBivariate(double tolerance) {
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

    REMLSummary::VarianceLayout layout;
    layout.trait1 = trait1;
    layout.trait2 = trait2;

    const std::vector<double> values = valuesOf(varcmp);
    const REMLSummary::VpEstimates vp =
        REMLSummary::calculateVp(varcmp, information, layout);

    if (!checkClose(vp.trait1.estimate, 0.9, tolerance,
                    "bivariate Vp1 estimate differs") ||
        !checkClose(vp.trait1.samplingVariance,
                    quadraticForm(information, totalGradient(9, trait1)),
                    tolerance, "bivariate Vp1 Jacobian variance differs") ||
        !checkClose(vp.trait1.samplingVariance, 0.048, tolerance,
                    "bivariate Vp1 variance differs from the design") ||
        !checkClose(vp.trait2.estimate, 0.75, tolerance,
                    "bivariate Vp2 estimate differs") ||
        !checkClose(vp.trait2.samplingVariance,
                    quadraticForm(information, totalGradient(9, trait2)),
                    tolerance, "bivariate Vp2 Jacobian variance differs") ||
        !checkClose(vp.trait2.samplingVariance, 0.051, tolerance,
                    "bivariate Vp2 variance differs from the design")) return false;

    for (int component : trait1) {
        const REMLSummary::Estimate estimate =
            REMLSummary::calculateHsq(varcmp, information, layout, vp, component);
        const double expected = values[static_cast<size_t>(component)] /
                                sumValues(values, trait1);
        if (!checkClose(estimate.estimate, expected, tolerance,
                        "bivariate trait1 ratio differs") ||
            !checkClose(estimate.samplingVariance,
                        quadraticForm(information,
                                      ratioGradient(values, trait1, {component})),
                        tolerance, "bivariate trait1 Jacobian variance differs")) {
            return false;
        }
    }

    for (int component : trait2) {
        const REMLSummary::Estimate estimate =
            REMLSummary::calculateHsq(varcmp, information, layout, vp, component);
        const double expected = values[static_cast<size_t>(component)] /
                                sumValues(values, trait2);
        if (!checkClose(estimate.estimate, expected, tolerance,
                        "bivariate trait2 ratio differs") ||
            !checkClose(estimate.samplingVariance,
                        quadraticForm(information,
                                      ratioGradient(values, trait2, {component})),
                        tolerance, "bivariate trait2 Jacobian variance differs")) {
            return false;
        }
    }

    for (int component : covariance) {
        const REMLSummary::Estimate estimate =
            REMLSummary::calculateHsq(varcmp, information, layout, vp, component);
        if (!check(estimate.estimate == -2.0 && estimate.samplingVariance == -2.0,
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
            const int block1 = componentBlock(i, trait1, trait2, covariance);
            const int block2 = componentBlock(j, trait1, trait2, covariance);
            const bool sameTraitBlock =
                (block1 == 0 && block2 == 0) || (block1 == 1 && block2 == 1);
            if (!sameTraitBlock) {
                perturbed(i, j) = static_cast<Scalar>(1000.0 + 10.0 * i + j);
            }
        }
    }

    const REMLSummary::VpEstimates perturbedVp =
        REMLSummary::calculateVp(varcmp, perturbed, layout);
    if (!check(perturbedVp.trait1.estimate == vp.trait1.estimate &&
                   perturbedVp.trait1.samplingVariance == vp.trait1.samplingVariance &&
                   perturbedVp.trait2.estimate == vp.trait2.estimate &&
                   perturbedVp.trait2.samplingVariance == vp.trait2.samplingVariance,
               "cross-trait or covariance Hi entries changed a Vp estimate")) {
        return false;
    }

    for (int component : trait1) {
        const REMLSummary::Estimate expected =
            REMLSummary::calculateHsq(varcmp, information, layout, vp, component);
        const REMLSummary::Estimate actual =
            REMLSummary::calculateHsq(varcmp, perturbed, layout, vp, component);
        if (!check(actual.estimate == expected.estimate &&
                       actual.samplingVariance == expected.samplingVariance,
                   "cross-trait or covariance Hi entries changed a trait1 ratio")) {
            return false;
        }
    }
    for (int component : trait2) {
        const REMLSummary::Estimate expected =
            REMLSummary::calculateHsq(varcmp, information, layout, vp, component);
        const REMLSummary::Estimate actual =
            REMLSummary::calculateHsq(varcmp, perturbed, layout, vp, component);
        if (!check(actual.estimate == expected.estimate &&
                       actual.samplingVariance == expected.samplingVariance,
                   "cross-trait or covariance Hi entries changed a trait2 ratio")) {
            return false;
        }
    }

    return true;
}

template <typename Scalar>
bool runAll(double tolerance) {
    return testUnivariate<Scalar>(tolerance) &&
           testBivariate<Scalar>(tolerance);
}

} // namespace

int main() {
    bool passed = true;
    if (!runAll<float>(1e-5)) {
        std::cerr << "float REML summary checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<double>(1e-12)) {
        std::cerr << "double REML summary checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
