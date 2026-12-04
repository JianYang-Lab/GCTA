#include "analysis/fastgwa/LinearRegression.h"

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected, double tolerance) {
    return std::fabs(actual - expected) <= tolerance;
}

bool test_fit(bool table) {
    const std::vector<double> predictor{1.0, 2.0, 3.0, 4.0, 5.0};
    const std::vector<double> phenotype{2.0, 4.0, 5.0, 4.0, 5.0};
    std::vector<double> result;
    const double slope = 0.6;
    const double intercept = 2.2;
    const double sse = 2.4;
    const double slope_se = std::sqrt(sse / 3.0 / 10.0);
    const double intercept_se = std::sqrt((sse / 3.0) * (1.0 / 5.0 + 9.0 / 10.0));
    const double r_squared = 0.6;

    const Eigen::MatrixXd summary = linear_regression::fit(phenotype, predictor, result, table);
    const bool values_ok =
        check(result.size() == 5, "regression result size differs") &&
        check(close(result[0], slope, 1e-12), "regression slope differs") &&
        check(close(result[1], slope_se, 1e-12), "regression slope SE differs") &&
        check(close(result[3], r_squared, 1e-12), "regression R squared differs") &&
        check(close(result[4], std::sqrt(r_squared), 1e-12), "regression correlation differs");
    if (!values_ok) return false;
    if (!table) return true;
    if (!check(summary.rows() == 3 && summary.cols() == 3, "regression summary size differs")) return false;
    if (!check(close(summary(0, 0), intercept, 1e-12), "regression intercept differs")) return false;
    if (!check(close(summary(0, 1), intercept_se, 1e-12), "regression intercept SE differs")) return false;
    if (!check(close(summary(1, 0), slope, 1e-12), "summary slope differs")) return false;
    if (!check(close(summary(1, 1), slope_se, 1e-12), "summary slope SE differs")) return false;
    if (!check(close(summary(2, 0), r_squared, 1e-12), "summary R squared differs")) return false;
    return check(std::isfinite(summary(0, 2)) && summary(0, 2) >= 0.0 && summary(0, 2) <= 1.0,
                 "summary intercept P value differs");
}

} // namespace

int main() {
    const bool passed = test_fit(false) && test_fit(true);
    if (!passed) return 1;
    std::cout << "fastGWA edge tests passed" << std::endl;
    return 0;
}
