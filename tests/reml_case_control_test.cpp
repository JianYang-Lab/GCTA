#include "analysis/REMLCaseControl.h"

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

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const std::string &message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

std::string stripAnsi(std::string text) {
    std::string clean;
    for(std::size_t i = 0; i < text.size();) {
        if(text[i] == '\033' && i + 1 < text.size() && text[i + 1] == '[') {
            i += 2;
            while(i < text.size() && text[i] != 'm') i++;
            if(i < text.size()) i++;
            continue;
        }
        clean += text[i++];
    }
    return clean;
}

class Capture {
public:
    Capture() : saved_(std::cout.rdbuf(stream_.rdbuf())) {}
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(saved_);
    }
    std::string str() const { return stream_.str(); }

private:
    std::ostringstream stream_;
    std::streambuf *saved_;
};

template<typename Callback>
std::string captureStdout(Callback callback) {
    Capture capture;
    callback();
    return stripAnsi(capture.str());
}

bool expectEqual(const std::string &actual, const std::string &expected,
                 const std::string &label) {
    if(actual == expected) return true;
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
                               .time_since_epoch().count();
        path = std::filesystem::temp_directory_path()
            / ("gcta_reml_case_control_test_" + std::to_string(stamp) + "_"
               + std::to_string(processId()));
        std::filesystem::create_directories(path);
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
    bool valid() const { return std::filesystem::is_directory(path); }

    std::filesystem::path path;
};

template<typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

template<typename Scalar>
bool expectClassification(const Vector<Scalar> &phenotype, bool bivariate,
                          double initialProportion, bool expectedResult,
                          double expectedProportion,
                          const std::string &expectedLog,
                          const std::string &label) {
    double proportion = initialProportion;
    bool result = false;
    const std::string log = captureStdout([&]() {
        result = REMLCaseControl::classify(phenotype, bivariate, proportion);
    });
    bool ok = check(result == expectedResult, label + " result differs");
    ok = check(proportion == expectedProportion,
               label + " proportion differs: " + std::to_string(proportion))
        && ok;
    return expectEqual(log, expectedLog, label + " log") && ok;
}

template<typename Scalar>
bool testEncodings() {
    const std::string univariate =
        "Assuming a disease phenotype for a case-control study: ";
    const std::string counts = "2 cases and 2 controls ";

    Vector<Scalar> zeroOne(4);
    zeroOne << 0, 1, 1, 0;
    if(!expectClassification(zeroOne, false, -1.0, true, 0.5,
                             univariate + counts, "zero/one univariate")) {
        return false;
    }
    if(!expectClassification(zeroOne, true, -1.0, true, 0.5, counts,
                             "zero/one bivariate")) {
        return false;
    }

    Vector<Scalar> oneTwo(4);
    oneTwo << 1, 2, 2, 1;
    if(!expectClassification(oneTwo, false, -1.0, true, 0.5,
                             univariate + counts, "one/two univariate")) {
        return false;
    }
    if(!expectClassification(oneTwo, true, -1.0, true, 0.5, counts,
                             "one/two bivariate")) {
        return false;
    }

    // Every other exactly-two-value pair stays a case-control phenotype with
    // a zero case count, as the legacy code accepted it.
    Vector<Scalar> arbitrary(4);
    arbitrary << 0, 2, 2, 0;
    if(!expectClassification(arbitrary, false, -1.0, true, 0.0,
                             univariate + "0 cases and 4 controls ",
                             "arbitrary pair")) {
        return false;
    }

    // Three distinct values are neither logged nor classified, and the
    // caller's proportion is left alone.
    Vector<Scalar> threeLevels(4);
    threeLevels << 0, 1, 2, 1;
    return expectClassification(threeLevels, false, 0.75, false, 0.75, "",
                                "three levels");
}

#ifndef _WIN32
bool expectFatal(const std::filesystem::path &directory,
                 const std::function<void()> &action,
                 const std::string &expected, const std::string &label) {
    static int caseIndex = 0;
    const auto path = directory
        / ("fatal_" + std::to_string(processId()) + "_"
           + std::to_string(caseIndex++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    if(child < 0) return check(false, "could not fork " + label);
    if(child == 0) {
        if(!freopen(path.c_str(), "w", stdout)) _exit(2);
        action();
        _exit(0);
    }

    int status = 0;
    if(waitpid(child, &status, 0) != child) {
        return check(false, "could not wait for " + label);
    }
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)),
                               std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    if(!check(WIFEXITED(status) && WEXITSTATUS(status) != 0,
              label + " was accepted")) {
        return false;
    }
    return expectEqual(stripAnsi(contents), expected, label + " diagnostic");
}
#endif

bool testFatalCases(const std::filesystem::path &directory) {
#ifndef _WIN32
    const std::string singleton =
        "Only 1 type(s) of phenotype values observed: 3.5\t\n"
        "Error: invalid phenotype. Please check the phenotype file.\n"
        "An error occurs, please check the options or data\n";
    Vector<float> singletonFloat(1);
    singletonFloat << 3.5F;
    if(!expectFatal(directory,
                    [&]() {
                        double proportion = -1.0;
                        REMLCaseControl::classify(singletonFloat, false,
                                                  proportion);
                    },
                    singleton, "float singleton")) {
        return false;
    }
    Vector<double> singletonDouble(1);
    singletonDouble << 3.5;
    if(!expectFatal(directory,
                    [&]() {
                        double proportion = -1.0;
                        REMLCaseControl::classify(singletonDouble, false,
                                                  proportion);
                    },
                    singleton, "double singleton")) {
        return false;
    }

    const std::string empty =
        "Only 0 type(s) of phenotype values observed: \n"
        "Error: invalid phenotype. Please check the phenotype file.\n"
        "An error occurs, please check the options or data\n";
    Vector<float> emptyFloat(0);
    if(!expectFatal(directory,
                    [&]() {
                        double proportion = -1.0;
                        REMLCaseControl::classify(emptyFloat, false, proportion);
                    },
                    empty, "float empty")) {
        return false;
    }
    Vector<double> emptyDouble(0);
    return expectFatal(directory,
                       [&]() {
                           double proportion = -1.0;
                           REMLCaseControl::classify(emptyDouble, false,
                                                     proportion);
                       },
                       empty, "double empty");
#else
    (void)directory;
    return true;
#endif
}

}

int main() {
    TempDirectory directory;
    if(!directory.valid()) {
        std::cerr << "could not create temporary directory" << std::endl;
        return 1;
    }

    bool success = true;
    success = testEncodings<float>() && success;
    success = testEncodings<double>() && success;
    success = testFatalCases(directory.path) && success;
    if(!success) {
        std::cerr << "analysis.reml_case_control failed" << std::endl;
        return 1;
    }

    std::cout << "analysis.reml_case_control passed" << std::endl;
    return 0;
}
