#include "analysis/reml/REMLEnvironment.h"

#include <Eigen/Dense>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
#include <string>
#include <sys/types.h>
#include <system_error>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

constexpr int K_SAMPLE_COUNT = 8;

template <typename Scalar>
using Matrix = reml_environment::Matrix<Scalar>;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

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

std::string strip_ansi(std::string text) {
    std::string clean;
    for (std::size_t i = 0; i < text.size();) {
        if (text[i] == '\033' && i + 1 < text.size() && text[i + 1] == '[') {
            i += 2;
            while (i < text.size() && text[i] != 'm') i++;
            if (i < text.size()) i++;
            continue;
        }
        clean += text[i++];
    }
    return clean;
}

bool expect_equal(const std::string& actual, const std::string& expected,
                  const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected
              << "]\nactual:\n[" << actual << "]" << std::endl;
    return false;
}

long process_id() {
#ifdef _WIN32
    return 0;
#else
    return static_cast<long>(getpid());
#endif
}

class TempDirectory {
  public:
    TempDirectory() {
        const auto stamp = std::chrono::high_resolution_clock::now()
                               .time_since_epoch()
                               .count();
        path_ = std::filesystem::temp_directory_path() / ("gcta_reml_environment_test_" + std::to_string(stamp) + "_" + std::to_string(process_id()));
        std::filesystem::create_directories(path_);
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path_, error);
    }
    bool valid() const {
        return std::filesystem::is_directory(path_);
    }

    std::filesystem::path path_;
};

// Row numbers are deliberately not S1, S2, ... so a helper that trusted record
// order or id order would land on the wrong rows.
std::map<std::string, int> sample_rows() {
    std::map<std::string, int> rows;
    rows["S1"] = 5;
    rows["S2"] = 0;
    rows["S3"] = 7;
    rows["S4"] = 2;
    rows["S5"] = 1;
    rows["S6"] = 6;
    rows["S7"] = 3;
    rows["S8"] = 4;
    return rows;
}

std::vector<std::string> all_sample_ids() {
    return {"S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8"};
}

struct Records {
    std::vector<std::string> quantitative_ids_;
    std::vector<std::vector<std::string>> quantitative_values_;
    std::vector<std::string> categorical_ids_;
    std::vector<std::vector<std::string>> categorical_values_;
};

// The quantitative records arrive permuted, GHOST has no row in sampleRows and
// must be skipped, and three values carry a numeric prefix that atof accepts.
// Every retained sample is covered so no uninitialized row is ever read.
//
// The categorical records cover seven of the eight samples: S3 has no record
// and therefore keeps the default empty level, while GHOST's level Z must not
// appear in the indicator matrix or the factor would exceed n / 2 classes.
Records fixture_records() {
    Records records;
    records.quantitative_ids_ = {
        "S7", "S1", "GHOST", "S5", "S3", "S8", "S2", "S6", "S4"};
    records.quantitative_values_ = {
        {"1.5", "-2.5"},
        {"-0.5", "3.5"},
        {"99.0", "-99.0"},
        {"2.25var", "0.75"},
        {"-1.25abc", "-0.75"},
        {"0.25", "1.25e0junk"},
        {"3.0", "-1.0"},
        {"-3.5", "2.75"},
        {"0.5", "-3.0"}};
    records.categorical_ids_ = {
        "S6", "S2", "S8", "GHOST", "S1", "S4", "S7", "S5"};
    records.categorical_values_ = {
        {"B"}, {"A"}, {"C"}, {"Z"}, {"B"}, {"A"}, {"C"}, {"A"}};
    return records;
}

template <typename Scalar>
reml_environment::Factors<Scalar> aligned_factors(const Records& records,
                                                  int quantitative_count,
                                                  int categorical_count) {
    return reml_environment::align_factors<Scalar>(
        K_SAMPLE_COUNT, sample_rows(), quantitative_count > 0, quantitative_count,
        records.quantitative_ids_, records.quantitative_values_,
        categorical_count > 0, categorical_count, records.categorical_ids_,
        records.categorical_values_);
}

// Symmetric, non-diagonal and distinct from the other base matrix. Every entry
// is a binary fraction so float and double arithmetic agree exactly.
template <typename Scalar>
Matrix<Scalar> base_a() {
    Matrix<Scalar> matrix(K_SAMPLE_COUNT, K_SAMPLE_COUNT);
    for (int i = 0; i < K_SAMPLE_COUNT; i++) {
        for (int j = 0; j < K_SAMPLE_COUNT; j++) {
            matrix(i, j) = static_cast<Scalar>(
                0.125 * (i + 1) * (j + 1) + (i == j ? 2.0 : 0.25));
        }
    }
    return matrix;
}

template <typename Scalar>
Matrix<Scalar> base_b() {
    Matrix<Scalar> matrix(K_SAMPLE_COUNT, K_SAMPLE_COUNT);
    for (int i = 0; i < K_SAMPLE_COUNT; i++) {
        for (int j = 0; j < K_SAMPLE_COUNT; j++) {
            matrix(i, j) = static_cast<Scalar>(
                -0.0625 * (i + 1) * (j + 1) + (i == j ? 3.5 : 0.5));
        }
    }
    return matrix;
}

template <typename Scalar>
Matrix<Scalar> residual_matrix() {
    Matrix<Scalar> matrix = Matrix<Scalar>::Zero(K_SAMPLE_COUNT, K_SAMPLE_COUNT);
    for (int i = 0; i < K_SAMPLE_COUNT; i++) {
        matrix(i, i) = static_cast<Scalar>(4.0 - 0.25 * i);
    }
    return matrix;
}

template <typename Scalar>
bool expect_interaction(const Matrix<Scalar>& actual,
                        const Matrix<Scalar>& base,
                        const std::vector<Scalar>& factor,
                        const std::string& label) {
    bool ok = check(actual.rows() == K_SAMPLE_COUNT && actual.cols() == K_SAMPLE_COUNT,
                    label + " shape differs");
    for (int i = 0; i < K_SAMPLE_COUNT; i++) {
        for (int j = 0; j < K_SAMPLE_COUNT; j++) {
            const Scalar expected =
                base(i, j) * static_cast<Scalar>(factor[i] * factor[j]);
            if (actual(i, j) == expected) continue;
            ok = check(false, label + " entry (" + std::to_string(i) + "," + std::to_string(j) + ") is " + std::to_string(actual(i, j)) + ", expected " + std::to_string(expected));
        }
    }
    return ok;
}

// The categorical interaction uses the full indicator matrix, so entry (i, j)
// is the base value times the dot product of rows i and j, which is one only
// when both samples share a level.
template <typename Scalar>
bool expect_categorical_interaction(const Matrix<Scalar>& actual,
                                    const Matrix<Scalar>& base,
                                    const Matrix<Scalar>& indicator,
                                    const std::string& label) {
    bool ok = check(actual.rows() == K_SAMPLE_COUNT && actual.cols() == K_SAMPLE_COUNT,
                    label + " shape differs");
    for (int i = 0; i < K_SAMPLE_COUNT; i++) {
        for (int j = 0; j < K_SAMPLE_COUNT; j++) {
            Scalar shared = 0;
            for (int level = 0; level < indicator.cols(); level++) {
                shared += indicator(i, level) * indicator(j, level);
            }
            const Scalar expected = base(i, j) * shared;
            if (actual(i, j) == expected) continue;
            ok = check(false, label + " entry (" + std::to_string(i) + "," + std::to_string(j) + ") is " + std::to_string(actual(i, j)) + ", expected " + std::to_string(expected));
        }
    }
    return ok;
}

template <typename Scalar>
Matrix<Scalar> expected_indicator() {
    Matrix<Scalar> indicator = Matrix<Scalar>::Zero(K_SAMPLE_COUNT, 4);
    indicator(0, 1) = static_cast<Scalar>(1);
    indicator(1, 1) = static_cast<Scalar>(1);
    indicator(2, 1) = static_cast<Scalar>(1);
    indicator(3, 3) = static_cast<Scalar>(1);
    indicator(4, 3) = static_cast<Scalar>(1);
    indicator(5, 2) = static_cast<Scalar>(1);
    indicator(6, 2) = static_cast<Scalar>(1);
    indicator(7, 0) = static_cast<Scalar>(1);
    return indicator;
}

template <typename Scalar>
std::vector<Scalar> expected_quantitative(int column) {
    const double values[K_SAMPLE_COUNT][2] = {
        {3.0, -1.0},
        {2.25, 0.75},
        {0.5, -3.0},
        {1.5, -2.5},
        {0.25, 1.25},
        {-0.5, 3.5},
        {-3.5, 2.75},
        {-1.25, -0.75}};
    std::vector<Scalar> factor(K_SAMPLE_COUNT);
    for (int i = 0; i < K_SAMPLE_COUNT; i++) {
        factor[i] = static_cast<Scalar>(values[i][column]);
    }
    return factor;
}

template <typename Scalar>
bool test_factors() {
    const reml_environment::Factors<Scalar> factors =
        aligned_factors<Scalar>(fixture_records(), 2, 1);

    const Eigen::MatrixXd expected_quantitative_matrix =
        (Eigen::MatrixXd(8, 2) << 3.0, -1.0,
         2.25, 0.75,
         0.5, -3.0,
         1.5, -2.5,
         0.25, 1.25,
         -0.5, 3.5,
         -3.5, 2.75,
         -1.25, -0.75)
            .finished();
    if (!expect_exact(factors.quantitative_, expected_quantitative_matrix,
                      "quantitative factors")) return false;

    // Sorted levels are "", "A", "B", "C"; the full indicator matrix keeps the
    // empty reference level that reml_design drops later.
    if (!check(factors.categorical_.size() == 1,
               "categorical factor count differs")) return false;
    return expect_exact(factors.categorical_[0], expected_indicator<Scalar>(),
                        "categorical factors");
}

template <typename Scalar>
bool test_interactions() {
    const reml_environment::Factors<Scalar> factors =
        aligned_factors<Scalar>(fixture_records(), 2, 1);
    const Matrix<Scalar> matrix_a = base_a<Scalar>();
    const Matrix<Scalar> matrix_b = base_b<Scalar>();
    const Matrix<Scalar> residual = residual_matrix<Scalar>();

    std::vector<Matrix<Scalar>> components(9);
    components[0] = matrix_a;
    components[1] = matrix_b;
    components[8] = residual;
    reml_environment::append_interactions<Scalar>(components, 2, factors);

    if (!check(components.size() == 9, "component count differs")) return false;

    const std::vector<Scalar> quantitative0 = expected_quantitative<Scalar>(0);
    const std::vector<Scalar> quantitative1 = expected_quantitative<Scalar>(1);
    const Matrix<Scalar> indicator = expected_indicator<Scalar>();

    bool ok = true;
    ok = expect_exact(components[0], matrix_a, "base GRM 0") && ok;
    ok = expect_exact(components[1], matrix_b, "base GRM 1") && ok;
    ok = expect_interaction(components[2], matrix_a, quantitative0,
                            "qE 0 with GRM 0") &&
         ok;
    ok = expect_interaction(components[3], matrix_b, quantitative0,
                            "qE 0 with GRM 1") &&
         ok;
    ok = expect_interaction(components[4], matrix_a, quantitative1,
                            "qE 1 with GRM 0") &&
         ok;
    ok = expect_interaction(components[5], matrix_b, quantitative1,
                            "qE 1 with GRM 1") &&
         ok;
    ok = expect_categorical_interaction(components[6], matrix_a, indicator,
                                        "categorical with GRM 0") &&
         ok;
    ok = expect_categorical_interaction(components[7], matrix_b, indicator,
                                        "categorical with GRM 1") &&
         ok;
    ok = expect_exact(components[8], residual, "residual") && ok;
    return ok;
}

template <typename Scalar>
bool test_zero_grm() {
    const reml_environment::Factors<Scalar> factors =
        aligned_factors<Scalar>(fixture_records(), 2, 1);
    const Matrix<Scalar> residual = residual_matrix<Scalar>();

    std::vector<Matrix<Scalar>> components(1);
    components[0] = residual;
    reml_environment::append_interactions<Scalar>(components, 0, factors);

    bool ok = check(components.size() == 1,
                    "zero-GRM component count differs");
    ok = expect_exact(components[0], residual, "zero-GRM residual") && ok;
    ok = check(factors.quantitative_.rows() == K_SAMPLE_COUNT && factors.quantitative_.cols() == 2,
               "zero-GRM quantitative factors differ") &&
         ok;
    return check(factors.categorical_.size() == 1,
                 "zero-GRM categorical factors differ") &&
           ok;
}

bool expect_indices(const std::vector<int>& actual,
                    const std::vector<int>& expected,
                    const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs: expected [";
    for (std::size_t i = 0; i < expected.size(); i++) {
        if (i > 0) std::cerr << ", ";
        std::cerr << expected[i];
    }
    std::cerr << "], actual [";
    for (std::size_t i = 0; i < actual.size(); i++) {
        if (i > 0) std::cerr << ", ";
        std::cerr << actual[i];
    }
    std::cerr << "]" << std::endl;
    return false;
}

// The expected vectors are literal: slot order is base GRMs, then each
// quantitative factor with the GRM index fastest, then each categorical
// factor, then the residual.
bool test_component_indices() {
    bool ok = true;
    ok = expect_indices(reml_environment::component_indices(0, 0, 0), {0},
                        "component indices (0, 0, 0)") &&
         ok;
    ok = expect_indices(reml_environment::component_indices(1, 0, 0), {0, 1},
                        "component indices (1, 0, 0)") &&
         ok;
    ok = expect_indices(reml_environment::component_indices(2, 0, 0), {0, 1, 2},
                        "component indices (2, 0, 0)") &&
         ok;
    ok = expect_indices(reml_environment::component_indices(2, 1, 1),
                        {0, 1, 2, 3, 4, 5, 6},
                        "component indices (2, 1, 1)") &&
         ok;
    return ok;
}

#ifndef _WIN32
bool expect_fatal(const std::filesystem::path& directory,
                  const std::function<void()>& action,
                  const std::string& expected, const std::string& label) {
    static int case_index = 0;
    const auto path = directory / ("fatal_" + std::to_string(process_id()) + "_" + std::to_string(case_index++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        action();
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) {
        return check(false, "could not wait for " + label);
    }
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)),
                               std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    if (!check(WIFEXITED(status) && WEXITSTATUS(status) != 0,
               label + " was accepted")) {
        return false;
    }
    return expect_equal(strip_ansi(contents), expected, label + " diagnostic");
}

template <typename Scalar>
bool test_fatal_cases(const std::filesystem::path& directory) {
    Records single_class;
    single_class.categorical_ids_ = all_sample_ids();
    for (int i = 0; i < K_SAMPLE_COUNT; i++) {
        single_class.categorical_values_.push_back({"A"});
    }
    const std::string single_class_error =
        "Error: the 1th environmental factor has only one class.\n"
        "An error occurs, please check the options or data\n";
    if (!expect_fatal(
            directory,
            [&]() {
                aligned_factors<Scalar>(single_class, 0, 1);
            },
            single_class_error, "single-class factor")) {
        return false;
    }

    // The first factor is valid, so the index in the second factor's message
    // pins the 1-based numbering.
    Records second_single_class;
    second_single_class.categorical_ids_ = all_sample_ids();
    for (int i = 0; i < K_SAMPLE_COUNT; i++) {
        second_single_class.categorical_values_.push_back(
            {i % 2 == 0 ? "A" : "B", "C"});
    }
    const std::string second_single_class_error =
        "Error: the 2th environmental factor has only one class.\n"
        "An error occurs, please check the options or data\n";
    if (!expect_fatal(
            directory,
            [&]() {
                aligned_factors<Scalar>(second_single_class, 0, 2);
            },
            second_single_class_error, "second single-class factor")) {
        return false;
    }

    Records too_many;
    too_many.categorical_ids_ = all_sample_ids();
    const std::vector<std::string> five_levels = {
        "A", "B", "C", "D", "E", "A", "B", "C"};
    for (int i = 0; i < K_SAMPLE_COUNT; i++) {
        too_many.categorical_values_.push_back({five_levels[i]});
    }
    const std::string too_many_error =
        "Error: too many classes for the 1th environmental factor. \n"
        "Please make sure you input a discrete variable as the environmental factor.\n"
        "An error occurs, please check the options or data\n";
    return expect_fatal(
        directory,
        [&]() {
            aligned_factors<Scalar>(too_many, 0, 1);
        },
        too_many_error, "too many classes");
}
#endif

} // namespace

int main() {
    bool success = true;
    success = test_component_indices() && success;
    success = test_factors<float>() && success;
    success = test_factors<double>() && success;
    success = test_interactions<float>() && success;
    success = test_interactions<double>() && success;
    success = test_zero_grm<float>() && success;
    success = test_zero_grm<double>() && success;
#ifndef _WIN32
    TempDirectory directory;
    if (!directory.valid()) {
        std::cerr << "could not create temporary directory" << std::endl;
        return 1;
    }
    success = test_fatal_cases<float>(directory.path_) && success;
    success = test_fatal_cases<double>(directory.path_) && success;
#endif
    if (!success) {
        std::cerr << "analysis.reml_environment failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_environment passed" << std::endl;
    return 0;
}
