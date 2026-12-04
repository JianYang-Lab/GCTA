#include "analysis/he/HEBivariate.h"
#include "analysis/he/HERegression.h"

#include <Eigen/Dense>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <sstream>
#include <cstdlib>
#include <string>
#include <sys/types.h>
#include <system_error>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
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

class Capture {
  public:
    Capture() : saved_(std::cout.rdbuf(stream_.rdbuf())) {
    }
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(saved_);
    }
    std::string str() const {
        return stream_.str();
    }

  private:
    std::ostringstream stream_;
    std::streambuf* saved_;
};

template <typename Callback>
std::string capture_stdout(Callback callback) {
    Capture capture;
    callback();
    return strip_ansi(capture.str());
}

bool expect_equal(const std::string& actual, const std::string& expected,
                  const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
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
        path_ = std::filesystem::temp_directory_path() / ("gcta_he_bivariate_layout_test_" + std::to_string(stamp) + "_" + std::to_string(process_id()));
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

template <typename Scalar>
bool expect_phenotypes(const he_regression::Vector<Scalar>& actual,
                       const std::vector<double>& expected,
                       const std::string& label) {
    bool ok = check(actual.size() == static_cast<int>(expected.size()),
                    label + " size is " + std::to_string(actual.size()) + ", expected " + std::to_string(expected.size()));
    const std::size_t common =
        std::min(static_cast<std::size_t>(actual.size()), expected.size());
    for (std::size_t i = 0; i < common; i++) {
        const auto value = static_cast<double>(actual(static_cast<int>(i)));
        if (std::isnan(expected[i])) {
            if (std::isnan(value)) continue;
            ok = check(false, label + " row " + std::to_string(i) + " is " + std::to_string(value) + ", expected NaN");
            continue;
        }
        if (value == expected[i]) continue;
        ok = check(false, label + " row " + std::to_string(i) + " is " + std::to_string(value) + ", expected " + std::to_string(expected[i]));
    }
    return ok;
}

bool expect_indices(const std::vector<int>& actual,
                    const std::vector<int>& expected,
                    const std::string& label) {
    bool ok = check(actual.size() == expected.size(),
                    label + " size is " + std::to_string(actual.size()) + ", expected " + std::to_string(expected.size()));
    const std::size_t common = std::min(actual.size(), expected.size());
    for (std::size_t i = 0; i < common; i++) {
        if (actual[i] == expected[i]) continue;
        ok = check(false, label + " row " + std::to_string(i) + " is " + std::to_string(actual[i]) + ", expected " + std::to_string(expected[i]));
    }
    return ok;
}

template <typename Scalar>
bool test_layout(const std::string& label) {
    // Common IDs are in final keep/GRM order; full GRM order differs and
    // indices 4 and 8 are GRM members that are not common.
    const std::vector<std::string> common_ids{
        "F2:I2",
        "F1:I1",
        "F5:I5",
        "F6:I6",
        "F8:I8",
        "F9:I9",
    };
    const std::vector<std::string> grm_ids{
        "F1:I1",
        "F2:I2",
        "F5:I5",
        "F6:I6",
        "F7:I7",
        "F8:I8",
        "F9:I9",
        "F10:I10",
        "F3:I3",
    };
    // Shuffled phenotype records, unknown IDs in the middle, and a second
    // record for F1:I1 and F2:I2 whose values must lose to the first record.
    const std::vector<std::string> phenotype_ids{
        "F9:I9",
        "F1:I1",
        "F5:I5",
        "F3:I3",
        "F8:I8",
        "F1:I1",
        "F6:I6",
        "F7:I7",
        "F2:I2",
        "F2:I2",
    };
    const std::vector<std::vector<std::string>> phenotype_values{
        {"x", "NA", "na"},
        {"x", "1.5", "2.5"},
        {"x", "-9.0", "NA"},
        {"x", "7", "8"},
        {"x", "3.25xyz", ""},
        {"x", "111", "222"},
        {"x", "NaN", "NA"},
        {"x", "5", "6"},
        {"x", "NA", "-9"},
        {"x", "1.25", "2.75"},
    };

    he_bivariate::Layout<Scalar> layout;
    const std::string log = capture_stdout([&] {
        layout = he_bivariate::align_phenotypes<Scalar>(
            common_ids, phenotype_ids, phenotype_values, 2, 3, grm_ids);
    });

    bool ok = expect_equal(log,
                           "4 non-missing phenotypes for trait #1 and 3 for trait #2\n",
                           label + " count log");
    ok = expect_phenotypes(layout.first_phenotype_,
                           {1.5, -9.0,
                            std::numeric_limits<double>::quiet_NaN(), 3.25},
                           label + " trait 1") &&
         ok;
    ok = expect_phenotypes(layout.second_phenotype_, {2.5, 0.0, 0.0},
                           label + " trait 2") &&
         ok;
    ok = expect_indices(layout.first_grm_keep_, {0, 2, 3, 5},
                        label + " trait 1 GRM rows") &&
         ok;
    ok = expect_indices(layout.second_grm_keep_, {0, 5, 6},
                        label + " trait 2 GRM rows") &&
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
#endif

template <typename Scalar>
bool test_fatal_cases(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const std::vector<std::string> ids{"A", "B"};
    const std::vector<std::string> grm_ids{"A", "B"};

    const std::string first_missing =
        "0 non-missing phenotypes for trait #1 and 2 for trait #2\n"
        "Error: no non-missing phenotypes for trait 1.\n"
        "An error occurs, please check the options or data\n";
    const std::vector<std::vector<std::string>> first_missing_values{
        {"x", "NA", "1.5"},
        {"x", "-9", "2.5"},
    };
    if (!expect_fatal(directory, [&] { he_bivariate::align_phenotypes<Scalar>(
                                           ids, ids, first_missing_values, 2, 3, grm_ids); }, first_missing, "empty trait 1")) {
        return false;
    }

    const std::vector<std::vector<std::string>> second_missing_values{
        {"x", "1.5", "NA"},
        {"x", "2.5", "-9"},
    };
    const std::string second_missing =
        "2 non-missing phenotypes for trait #1 and 0 for trait #2\n"
        "Error: no non-missing phenotypes for trait 2.\n"
        "An error occurs, please check the options or data\n";
    return expect_fatal(directory, [&] { he_bivariate::align_phenotypes<Scalar>(
                                             ids, ids, second_missing_values, 2, 3, grm_ids); }, second_missing, "empty trait 2");
#endif
}

} // namespace

int main() {
    TempDirectory directory;
    if (!check(directory.valid(), "could not create temporary directory")) {
        return 1;
    }
    bool ok = test_layout<float>("float");
    ok = test_layout<double>("double") && ok;
    ok = test_fatal_cases<float>(directory.path_) && ok;
    ok = test_fatal_cases<double>(directory.path_) && ok;
    if (!ok) return 1;
    std::cout << "HE bivariate layout tests passed" << std::endl;
    return 0;
}
