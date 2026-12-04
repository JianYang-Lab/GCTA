#include "analysis/reml/REMLDesign.h"

#include <Eigen/Dense>

#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

// Capture the logger's console stream so the design's informational messages
// can be compared exactly.
class CoutCapture {
  public:
    CoutCapture() : saved_(std::cout.rdbuf(stream_.rdbuf())) {
    }
    ~CoutCapture() {
        std::cout.rdbuf(saved_);
    }
    std::string str() const {
        return stream_.str();
    }

  private:
    std::ostringstream stream_;
    std::streambuf* saved_;
};

template <typename Actual, typename Expected>
bool expect_exact(const Actual& actual, const Expected& expected,
                  const std::string& label) {
    const Eigen::MatrixXd actual_double = actual.template cast<double>();
    const Eigen::MatrixXd expected_double = expected.template cast<double>();
    if (actual_double.rows() != expected_double.rows() || actual_double.cols() != expected_double.cols()) {
        std::cerr << label << ": shape mismatch" << std::endl;
        return false;
    }
    for (int row = 0; row < actual_double.rows(); row++) {
        for (int column = 0; column < actual_double.cols(); column++) {
            if (actual_double(row, column) == expected_double(row, column)) continue;
            std::cerr << label << ": mismatch at (" << row << ", " << column
                      << "): " << actual_double(row, column) << " != "
                      << expected_double(row, column) << std::endl;
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool test_coefficient_matrix() {
    const std::vector<std::string> labels = {
        "gamma", "alpha", "beta", "alpha", "gamma", "beta", "alpha"};
    const Eigen::MatrixXd expected =
        (Eigen::MatrixXd(7, 3) << 0.0, 0.0, 1.0,
         1.0, 0.0, 0.0,
         0.0, 1.0, 0.0,
         1.0, 0.0, 0.0,
         0.0, 0.0, 1.0,
         0.0, 1.0, 0.0,
         1.0, 0.0, 0.0)
            .finished();
    const reml_design::Matrix<Scalar> coefficients =
        reml_design::coefficient_matrix<Scalar>(
            labels, "too many classes", "one class");
    return expect_exact(coefficients, expected, "coefficient matrix");
}

template <typename Scalar>
bool test_combined_design() {
    const int sample_count = 6;
    std::map<std::string, int> id_map;
    id_map["S3"] = 0;
    id_map["S1"] = 1;
    id_map["S5"] = 2;
    id_map["S2"] = 3;
    id_map["S4"] = 4;
    id_map["S6"] = 5;
    // Entries never referenced by a covariate file must not create rows.
    id_map["DECOY_A"] = 6;
    id_map["DECOY_B"] = 9;

    const std::vector<std::string> quantitative_ids = {
        "S2", "S6", "S4", "S1", "S3", "S5"};
    const std::vector<std::vector<std::string>> quantitative_values = {
        {"100.5", "1.25", "999.0"},
        {"600.5", "6.25", "999.0"},
        {"200.5", "2.25", "999.0"},
        {"300.5", "3.25", "999.0"},
        {"400.5", "4.25", "999.0"},
        {"500.5", "5.25", "999.0"}};

    // Three unsorted levels spread over six rows; the trailing field is a decoy
    // column because only one discrete covariate is declared. GHOST is absent
    // from idMap.
    const std::vector<std::string> discrete_ids = {
        "S5", "S3", "S1", "S4", "S2", "S6", "GHOST"};
    const std::vector<std::vector<std::string>> discrete_values = {
        {"zeta", "ignored"},
        {"mu", "ignored"},
        {"alpha", "ignored"},
        {"alpha", "ignored"},
        {"zeta", "ignored"},
        {"mu", "ignored"},
        {"omega", "ignored"}};

    // Levels alpha, mu, zeta in columns; the first sorted level is omitted.
    std::vector<reml_design::Matrix<Scalar>> environment_factors(1);
    environment_factors[0].resize(sample_count, 3);
    environment_factors[0] << 0.0, 1.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 0.0, 1.0,
        1.0, 0.0, 0.0,
        0.0, 0.0, 1.0,
        0.0, 1.0, 0.0;

    reml_design::Matrix<Scalar> quantitative_environment(sample_count, 2);
    quantitative_environment << 0.5, 10.0,
        1.5, 20.0,
        2.5, 30.0,
        3.5, 40.0,
        4.5, 50.0,
        5.5, 60.0;

    reml_design::Design<Scalar> design;
    std::string console;
    {
        CoutCapture capture;
        design = reml_design::construct_design<Scalar>(
            sample_count, id_map, true, 2, quantitative_ids, quantitative_values,
            true, 1, discrete_ids, discrete_values, environment_factors,
            quantitative_environment);
        console = capture.str();
    }

    const std::string expected_console =
        "2 quantitative variable(s) included as covariate(s).\n"
        "1 discrete variable(s) included as covariate(s).\n";
    if (!check(console == expected_console, "combined design console differs")) {
        std::cerr << "  console was: " << console << std::endl;
        return false;
    }
    if (!check(design.column_count_ == 9,
               "combined design column count is not 9")) return false;

    // Intercept, two quantitative columns, discrete mu/zeta, both qE columns,
    // then environment mu/zeta.
    const Eigen::MatrixXd expected =
        (Eigen::MatrixXd(6, 9) << 1.0, 400.5, 4.25, 1.0, 0.0, 0.5, 10.0, 1.0, 0.0,
         1.0, 300.5, 3.25, 0.0, 0.0, 1.5, 20.0, 0.0, 0.0,
         1.0, 500.5, 5.25, 0.0, 1.0, 2.5, 30.0, 0.0, 1.0,
         1.0, 100.5, 1.25, 0.0, 1.0, 3.5, 40.0, 0.0, 0.0,
         1.0, 200.5, 2.25, 0.0, 0.0, 4.5, 50.0, 0.0, 1.0,
         1.0, 600.5, 6.25, 1.0, 0.0, 5.5, 60.0, 1.0, 0.0)
            .finished();
    if (!check(static_cast<int>(design.matrix_.rows()) == expected.rows() && static_cast<int>(design.matrix_.cols()) == expected.cols(),
               "combined design shape differs")) return false;
    for (int column = 0; column < expected.cols(); column++) {
        std::ostringstream label;
        label << "combined design column " << column;
        if (!expect_exact(design.matrix_.col(column), expected.col(column),
                          label.str())) return false;
    }
    return true;
}

template <typename Scalar>
bool test_discrete_missing_id() {
    const int sample_count = 6;
    std::map<std::string, int> id_map;
    id_map["A"] = 0;
    id_map["B"] = 1;
    id_map["C"] = 2;
    id_map["D"] = 3;
    id_map["E"] = 4;
    id_map["F"] = 5;
    id_map["DECOY"] = 9;

    // C has no covariate row, so its level is the default empty string. That
    // level sorts before "1" and "2" and becomes the omitted reference; a
    // non-empty placeholder would instead leave C out of the reference level.
    const std::vector<std::string> discrete_ids = {
        "A", "B", "D", "E", "F", "GHOST"};
    const std::vector<std::vector<std::string>> discrete_values = {
        {"2"}, {"1"}, {"2"}, {"1"}, {"2"}, {"1"}};

    reml_design::Design<Scalar> design;
    std::string console;
    {
        CoutCapture capture;
        design = reml_design::construct_design<Scalar>(
            sample_count, id_map, false, 0, {}, {}, true, 1, discrete_ids,
            discrete_values, {}, reml_design::Matrix<Scalar>());
        console = capture.str();
    }

    if (!check(console == "1 discrete variable(s) included as covariate(s).\n",
               "missing-ID design console differs")) return false;
    if (!check(design.column_count_ == 3,
               "missing-ID design column count is not 3")) return false;

    const Eigen::MatrixXd expected =
        (Eigen::MatrixXd(6, 3) << 1.0, 0.0, 1.0,
         1.0, 1.0, 0.0,
         1.0, 0.0, 0.0,
         1.0, 0.0, 1.0,
         1.0, 1.0, 0.0,
         1.0, 0.0, 1.0)
            .finished();
    for (int column = 0; column < expected.cols(); column++) {
        std::ostringstream label;
        label << "missing-ID design column " << column;
        if (!expect_exact(design.matrix_.col(column), expected.col(column),
                          label.str())) return false;
    }
    return true;
}

} // namespace

int main() {
    bool success = true;
    success = test_coefficient_matrix<float>() && success;
    success = test_coefficient_matrix<double>() && success;
    success = test_combined_design<float>() && success;
    success = test_combined_design<double>() && success;
    success = test_discrete_missing_id<float>() && success;
    success = test_discrete_missing_id<double>() && success;
    if (!success) {
        std::cerr << "analysis.reml_design failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_design passed" << std::endl;
    return 0;
}
