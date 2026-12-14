#include "analysis/he/HEBivariate.h"
#include "analysis/he/HERegression.h"

#include <Eigen/Dense>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool check_output(const std::string& prefix, double tolerance) {
    std::ifstream input(prefix + ".HEreg");
    std::string section;
    bool cp_intercept = false;
    bool cp_slope = false;
    bool sd_intercept = false;
    bool sd_slope = false;
    std::string line;
    while (std::getline(input, line)) {
        if (line == "HE-CP") {
            section = "cp";
            continue;
        }
        if (line == "HE-SD") {
            section = "sd";
            continue;
        }
        std::istringstream fields(line);
        std::string name;
        double value = 0.0;
        if (!(fields >> name >> value)) continue;
        if (name == "Intercept" && section == "cp" && std::abs(value + 4.0 / 3.0) < tolerance) cp_intercept = true;
        if (name == "V(G)/Vp" && section == "cp" && std::abs(value - 2.0) < tolerance) cp_slope = true;
        if (name == "Intercept" && section == "sd" && std::abs(value + 2.5) < tolerance) sd_intercept = true;
        if (name == "V(G)/Vp" && section == "sd" && std::abs(value - 3.0) < tolerance) sd_slope = true;
    }
    return check(cp_intercept && cp_slope && sd_intercept && sd_slope,
                 "HE coefficient estimates differ from the independent OLS solution");
}

template <typename Scalar>
bool test_precision(const std::filesystem::path& directory, const std::string& name) {
    he_regression::Vector<Scalar> phenotype(3);
    phenotype << 1.0, 2.0, 3.0;
    const std::vector<int> grm_keep{0, 1, 2};
    const he_regression::Reader reader = [values = std::vector<float>{1.0f, 0.5f, 1.0f, 0.25f, 0.75f, 1.0f},
                                          position = std::size_t(0)]() mutable {
        return values[position++];
    };
    const std::vector<he_regression::Reader> readers{reader};
    bool closed = false;
    const he_regression::Finalize close_inputs = [&closed] { closed = true; };
    const std::string prefix = (directory / name).string();
    const he_regression::Input<Scalar> input{phenotype, grm_keep, 3, readers, close_inputs, prefix};
    he_regression::run(input);
    return check(closed, "HE inputs were not closed") && check_output(prefix, 2e-5);
}

template <typename Scalar>
bool test_skipped_rows_precision(const std::filesystem::path& directory, const std::string& name) {
    he_regression::Vector<Scalar> phenotype(3);
    phenotype << 1.0, 2.0, 3.0;
    // GRM rows 2 and 4 are not kept: row 2 sits between kept rows and row 4
    // trails the exhausted keep list, the shape that used to read past the end
    // of grm_keep. The kept pairs 1-0, 3-0 and 3-1 carry the effective
    // relationships, so the independent OLS solution is unchanged.
    const std::vector<int> grm_keep{0, 1, 3};
    const std::vector<float> grm_values{1.0f, 0.5f, 1.0f, 0.0f, 0.0f, 0.0f, 0.25f, 0.75f,
                                        0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    std::size_t reads = 0;
    const he_regression::Reader reader = [&] { return grm_values[reads++]; };
    const std::vector<he_regression::Reader> readers{reader};
    bool closed = false;
    const he_regression::Finalize close_inputs = [&closed] { closed = true; };
    const std::string prefix = (directory / name).string();
    const he_regression::Input<Scalar> input{phenotype, grm_keep, 5, readers, close_inputs, prefix};
    he_regression::run(input);
    return check(closed, "HE inputs were not closed") && check(reads == 15, "HE GRM read count differs") &&
           check_output(prefix, 2e-5);
}

template <typename Scalar>
bool test_row_reader_precision(const std::filesystem::path& directory, const std::string& name) {
    he_regression::Vector<Scalar> phenotype(3);
    phenotype << 1.0, 2.0, 3.0;
    const std::vector<int> grm_keep{0, 1, 2};
    const std::vector<float> grm_values{1.0f, 0.5f, 1.0f, 0.25f, 0.75f, 1.0f};
    std::size_t offset = 0;
    std::size_t legacy_reads = 0;
    const he_regression::RowReader row_reader = [&](float* dest, int count) {
        for (int j = 0; j < count; j++) dest[j] = grm_values[offset + static_cast<std::size_t>(j)];
        offset += static_cast<std::size_t>(count);
        return dest;
    };
    const he_regression::Reader reader = [&] {
        legacy_reads++;
        return 0.0f;
    };
    const std::vector<he_regression::Reader> readers{reader};
    const std::vector<he_regression::RowReader> row_readers{row_reader};
    bool closed = false;
    const he_regression::Finalize close_inputs = [&closed] { closed = true; };
    const std::string prefix = (directory / name).string();
    const he_regression::Input<Scalar> input{phenotype, grm_keep, 3, readers, close_inputs, prefix, row_readers};
    he_regression::run(input);
    return check(closed, "HE inputs were not closed") && check(offset == 6, "row-reader GRM read count differs") &&
           check(legacy_reads == 0, "row readers did not replace the per-value readers") && check_output(prefix, 2e-5);
}

template <typename Scalar>
bool test_skipped_rows_row_reader(const std::filesystem::path& directory, const std::string& name) {
    he_regression::Vector<Scalar> phenotype(3);
    phenotype << 1.0, 2.0, 3.0;
    // The same shape as test_skipped_rows_precision: rows 2 and 4 are dropped
    // and the row reader still consumes every value of the triangle.
    const std::vector<int> grm_keep{0, 1, 3};
    const std::vector<float> grm_values{1.0f, 0.5f, 1.0f, 0.0f, 0.0f, 0.0f, 0.25f, 0.75f,
                                        0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    std::size_t offset = 0;
    const he_regression::RowReader row_reader = [&](float* dest, int count) {
        for (int j = 0; j < count; j++) dest[j] = grm_values[offset + static_cast<std::size_t>(j)];
        offset += static_cast<std::size_t>(count);
        return dest;
    };
    const std::vector<he_regression::Reader> readers{[] { return 0.0f; }};
    const std::vector<he_regression::RowReader> row_readers{row_reader};
    bool closed = false;
    const he_regression::Finalize close_inputs = [&closed] { closed = true; };
    const std::string prefix = (directory / name).string();
    const he_regression::Input<Scalar> input{phenotype, grm_keep, 5, readers, close_inputs, prefix, row_readers};
    he_regression::run(input);
    return check(closed, "HE inputs were not closed") && check(offset == 15, "skipped-row GRM read count differs") &&
           check_output(prefix, 2e-5);
}

std::vector<float> bivariate_grm(bool second) {
    std::vector<float> values;
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j <= i; j++) {
            if (i == j) values.push_back(1.0f);
            else if (second) values.push_back(0.05f * (i + j) - 0.03f * (i - j));
            else values.push_back(0.1f * (i - j) + 0.02f * (i + j));
        }
    }
    return values;
}

bool check_bivariate_output(const std::string& prefix) {
    std::ifstream input(prefix + ".HEreg");
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(input, line)) lines.push_back(line);
    const std::vector<std::pair<std::string, double>> expected{
        {"Intercept_tr1", 0.871429},
        {"Intercept_tr2", 0.964286},
        {"Intercept_tr12", 0.195475},
        {"V(G1)/Vp_tr1", -3.9723},
        {"V(G1)/Vp_tr2", -2.60204},
        {"C(G1)/Vp_tr12", -1.38127},
        {"V(G2)/Vp_tr1", 1.58892},
        {"V(G2)/Vp_tr2", -1.53061},
        {"C(G2)/Vp_tr12", -0.0299678},
        {"Sum of V(G)/Vp_tr1", -2.38338},
        {"Sum of V(G)/Vp_tr2", -4.13265},
        {"Sum of C(G)/Vp_tr12", -1.41124},
        {"rG1", -0.429635},
        {"Total rG", -0.449664},
    };
    for (const auto& [name, reference] : expected) {
        bool found = false;
        for (const std::string& candidate : lines) {
            if (candidate.rfind(name, 0) != 0) continue;
            found = true;
            std::istringstream fields(candidate.substr(name.size()));
            double actual = 0.0;
            if (!check(static_cast<bool>(fields >> actual), "bivariate HE estimate is missing") ||
                !check(std::abs(actual - reference) <= 5e-4 * std::max(1.0, std::abs(reference)),
                       "bivariate HE estimate differs")) return false;
            break;
        }
        if (!check(found, ("bivariate HE row is missing: " + name).c_str())) return false;
    }
    const auto nan_row = std::find_if(lines.begin(), lines.end(), [](const std::string& candidate) {
        return candidate.rfind("rG2", 0) == 0;
    });
#if defined(__APPLE__)
    // glibc prints the NaN sentinel as -nan, Apple as nan.
    const char* nan_sentinel = "nan";
#else
    const char* nan_sentinel = "-nan";
#endif
    if (!check(nan_row != lines.end() && nan_row->find(nan_sentinel) != std::string::npos,
               "bivariate HE NaN sentinel differs")) return false;
    if (!check(std::find(lines.begin(), lines.end(), "N_tr1               6               ") != lines.end() &&
                   std::find(lines.begin(), lines.end(), "N_tr2               4               ") != lines.end(),
               "bivariate HE sample counts differ")) return false;
    return check(lines.size() >= 2 && lines[lines.size() - 1].empty() && lines[lines.size() - 2].empty(),
                 "bivariate HE final blank lines differ");
}

template <typename Scalar>
bool test_bivariate_precision(const std::filesystem::path& directory, const std::string& name) {
    he_regression::Vector<Scalar> first(6), second(4);
    first << 1.0, 2.0, 4.0, 3.0, 5.0, 6.0;
    second << 2.0, 1.0, 3.0, 5.0;
    const std::vector<int> first_keep{0, 1, 2, 3, 4, 5};
    const std::vector<int> second_keep{0, 2, 3, 5};
    const std::vector<float> first_grm = bivariate_grm(false);
    const std::vector<float> second_grm = bivariate_grm(true);
    std::size_t first_reads = 0, second_reads = 0;
    const he_regression::Reader first_reader = [&] { return first_grm[first_reads++]; };
    const he_regression::Reader second_reader = [&] { return second_grm[second_reads++]; };
    const std::vector<he_regression::Reader> readers{first_reader, second_reader};
    bool closed = false;
    const he_regression::Finalize close_inputs = [&closed] { closed = true; };
    const std::string prefix = (directory / (name + "_bivariate")).string();
    const he_bivariate::Input<Scalar> input{
        first,
        second,
        first_keep,
        second_keep,
        6,
        readers,
        close_inputs,
        prefix,
    };
    he_bivariate::run(input);
    return check(closed, "bivariate HE inputs were not closed") &&
           check(first_reads == 21 && second_reads == 21, "bivariate HE GRM read count differs") &&
           check_bivariate_output(prefix);
}

} // namespace

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_he_regression_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = test_precision<float>(directory, "float") && test_precision<double>(directory, "double") &&
                        test_skipped_rows_precision<float>(directory, "float_skipped") &&
                        test_skipped_rows_precision<double>(directory, "double_skipped") &&
                        test_row_reader_precision<float>(directory, "float_row") &&
                        test_row_reader_precision<double>(directory, "double_row") &&
                        test_skipped_rows_row_reader<float>(directory, "float_skipped_row") &&
                        test_skipped_rows_row_reader<double>(directory, "double_skipped_row") &&
                        test_bivariate_precision<float>(directory, "float") && test_bivariate_precision<double>(directory, "double");
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
