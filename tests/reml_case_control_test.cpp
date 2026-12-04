#include "analysis/reml/REMLCaseControl.h"

#include <Eigen/Dense>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>
#include <sys/types.h>
#include <system_error>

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
        path_ = std::filesystem::temp_directory_path() / ("gcta_reml_case_control_test_" + std::to_string(stamp) + "_" + std::to_string(process_id()));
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
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

template <typename Scalar>
bool expect_classification(const Vector<Scalar>& phenotype, bool bivariate,
                           double initial_proportion, bool expected_result,
                           double expected_proportion,
                           const std::string& expected_log,
                           const std::string& label) {
    double proportion = initial_proportion;
    bool result = false;
    const std::string log = capture_stdout([&]() {
        result = reml_case_control::classify(phenotype, bivariate, proportion);
    });
    bool ok = check(result == expected_result, label + " result differs");
    ok = check(proportion == expected_proportion,
               label + " proportion differs: " + std::to_string(proportion)) &&
         ok;
    return expect_equal(log, expected_log, label + " log") && ok;
}

template <typename Scalar>
bool test_encodings() {
    const std::string univariate =
        "Assuming a disease phenotype for a case-control study: ";
    const std::string counts = "2 cases and 2 controls ";

    Vector<Scalar> zero_one(4);
    zero_one << 0, 1, 1, 0;
    if (!expect_classification(zero_one, false, -1.0, true, 0.5,
                               univariate + counts, "zero/one univariate")) {
        return false;
    }
    if (!expect_classification(zero_one, true, -1.0, true, 0.5, counts,
                               "zero/one bivariate")) {
        return false;
    }

    Vector<Scalar> one_two(4);
    one_two << 1, 2, 2, 1;
    if (!expect_classification(one_two, false, -1.0, true, 0.5,
                               univariate + counts, "one/two univariate")) {
        return false;
    }
    if (!expect_classification(one_two, true, -1.0, true, 0.5, counts,
                               "one/two bivariate")) {
        return false;
    }

    // Every other exactly-two-value pair stays a case-control phenotype with
    // a zero case count, as the legacy code accepted it.
    Vector<Scalar> arbitrary(4);
    arbitrary << 0, 2, 2, 0;
    if (!expect_classification(arbitrary, false, -1.0, true, 0.0,
                               univariate + "0 cases and 4 controls ",
                               "arbitrary pair")) {
        return false;
    }

    // Three distinct values are neither logged nor classified, and the
    // caller's proportion is left alone.
    Vector<Scalar> three_levels(4);
    three_levels << 0, 1, 2, 1;
    return expect_classification(three_levels, false, 0.75, false, 0.75, "",
                                 "three levels");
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

bool test_fatal_cases(const std::filesystem::path& directory) {
#ifndef _WIN32
    const std::string singleton =
        "Only 1 type(s) of phenotype values observed: 3.5\t\n"
        "Error: invalid phenotype. Please check the phenotype file.\n"
        "An error occurs, please check the options or data\n";
    Vector<float> singleton_float(1);
    singleton_float << 3.5F;
    if (!expect_fatal(directory, [&]() {
                        double proportion = -1.0;
                        reml_case_control::classify(singleton_float, false,
                                                  proportion); }, singleton, "float singleton")) {
        return false;
    }
    Vector<double> singleton_double(1);
    singleton_double << 3.5;
    if (!expect_fatal(directory, [&]() {
                        double proportion = -1.0;
                        reml_case_control::classify(singleton_double, false,
                                                  proportion); }, singleton, "double singleton")) {
        return false;
    }

    const std::string empty =
        "Only 0 type(s) of phenotype values observed: \n"
        "Error: invalid phenotype. Please check the phenotype file.\n"
        "An error occurs, please check the options or data\n";
    Vector<float> empty_float(0);
    if (!expect_fatal(directory, [&]() {
                        double proportion = -1.0;
                        reml_case_control::classify(empty_float, false, proportion); }, empty, "float empty")) {
        return false;
    }
    Vector<double> empty_double(0);
    return expect_fatal(directory, [&]() {
                           double proportion = -1.0;
                           reml_case_control::classify(empty_double, false,
                                                     proportion); }, empty, "double empty");
#else
    (void)directory;
    return true;
#endif
}

} // namespace

int main() {
    TempDirectory directory;
    if (!directory.valid()) {
        std::cerr << "could not create temporary directory" << std::endl;
        return 1;
    }

    bool success = true;
    success = test_encodings<float>() && success;
    success = test_encodings<double>() && success;
    success = test_fatal_cases(directory.path_) && success;
    if (!success) {
        std::cerr << "analysis.reml_case_control failed" << std::endl;
        return 1;
    }

    std::cout << "analysis.reml_case_control passed" << std::endl;
    return 0;
}
