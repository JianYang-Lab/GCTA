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

std::string stripAnsi(std::string text) {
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
std::string captureStdout(Callback callback) {
    Capture capture;
    callback();
    return stripAnsi(capture.str());
}

bool expectEqual(const std::string& actual, const std::string& expected,
                 const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
    return false;
}

long processId() {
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
        path = std::filesystem::temp_directory_path() / ("gcta_he_bivariate_layout_test_" + std::to_string(stamp) + "_" + std::to_string(processId()));
        std::filesystem::create_directories(path);
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
    bool valid() const {
        return std::filesystem::is_directory(path);
    }

    std::filesystem::path path;
};

template <typename Scalar>
bool expectPhenotypes(const HERegression::Vector<Scalar>& actual,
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

bool expectIndices(const std::vector<int>& actual,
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
bool testLayout(const std::string& label) {
    // Common IDs are in final keep/GRM order; full GRM order differs and
    // indices 4 and 8 are GRM members that are not common.
    const std::vector<std::string> commonIds{
        "F2:I2",
        "F1:I1",
        "F5:I5",
        "F6:I6",
        "F8:I8",
        "F9:I9",
    };
    const std::vector<std::string> grmIds{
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
    const std::vector<std::string> phenotypeIds{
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
    const std::vector<std::vector<std::string>> phenotypeValues{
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

    HEBivariate::Layout<Scalar> layout;
    const std::string log = captureStdout([&] {
        layout = HEBivariate::alignPhenotypes<Scalar>(
            commonIds, phenotypeIds, phenotypeValues, 2, 3, grmIds);
    });

    bool ok = expectEqual(log,
                          "4 non-missing phenotypes for trait #1 and 3 for trait #2\n",
                          label + " count log");
    ok = expectPhenotypes(layout.firstPhenotype,
                          {1.5, -9.0,
                           std::numeric_limits<double>::quiet_NaN(), 3.25},
                          label + " trait 1") &&
         ok;
    ok = expectPhenotypes(layout.secondPhenotype, {2.5, 0.0, 0.0},
                          label + " trait 2") &&
         ok;
    ok = expectIndices(layout.firstGrmKeep, {0, 2, 3, 5},
                       label + " trait 1 GRM rows") &&
         ok;
    ok = expectIndices(layout.secondGrmKeep, {0, 5, 6},
                       label + " trait 2 GRM rows") &&
         ok;
    return ok;
}

#ifndef _WIN32
bool expectFatal(const std::filesystem::path& directory,
                 const std::function<void()>& action,
                 const std::string& expected, const std::string& label) {
    static int caseIndex = 0;
    const auto path = directory / ("fatal_" + std::to_string(processId()) + "_" + std::to_string(caseIndex++) + ".out");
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
    return expectEqual(stripAnsi(contents), expected, label + " diagnostic");
}
#endif

template <typename Scalar>
bool testFatalCases(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const std::vector<std::string> ids{"A", "B"};
    const std::vector<std::string> grmIds{"A", "B"};

    const std::string firstMissing =
        "0 non-missing phenotypes for trait #1 and 2 for trait #2\n"
        "Error: no non-missing phenotypes for trait 1.\n"
        "An error occurs, please check the options or data\n";
    const std::vector<std::vector<std::string>> firstMissingValues{
        {"x", "NA", "1.5"},
        {"x", "-9", "2.5"},
    };
    if (!expectFatal(directory, [&] { HEBivariate::alignPhenotypes<Scalar>(
                                          ids, ids, firstMissingValues, 2, 3, grmIds); }, firstMissing, "empty trait 1")) {
        return false;
    }

    const std::vector<std::vector<std::string>> secondMissingValues{
        {"x", "1.5", "NA"},
        {"x", "2.5", "-9"},
    };
    const std::string secondMissing =
        "2 non-missing phenotypes for trait #1 and 0 for trait #2\n"
        "Error: no non-missing phenotypes for trait 2.\n"
        "An error occurs, please check the options or data\n";
    return expectFatal(directory, [&] { HEBivariate::alignPhenotypes<Scalar>(
                                            ids, ids, secondMissingValues, 2, 3, grmIds); }, secondMissing, "empty trait 2");
#endif
}

} // namespace

int main() {
    TempDirectory directory;
    if (!check(directory.valid(), "could not create temporary directory")) {
        return 1;
    }
    bool ok = testLayout<float>("float");
    ok = testLayout<double>("double") && ok;
    ok = testFatalCases<float>(directory.path) && ok;
    ok = testFatalCases<double>(directory.path) && ok;
    if (!ok) return 1;
    std::cout << "HE bivariate layout tests passed" << std::endl;
    return 0;
}
