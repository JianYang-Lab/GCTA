#include "analysis/REMLReducedModel.h"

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
#include <vector>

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

std::string indices(const std::vector<int> &values) {
    std::ostringstream stream;
    stream << "[";
    for(std::size_t i = 0; i < values.size(); i++) {
        if(i > 0) stream << ", ";
        stream << values[i];
    }
    stream << "]";
    return stream.str();
}

bool expectIndices(const std::vector<int> &actual,
                   const std::vector<int> &expected, const std::string &label) {
    if(actual == expected) return true;
    std::cerr << label << " differs: expected " << indices(expected)
              << ", actual " << indices(actual) << std::endl;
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
            / ("gcta_reml_component_selection_test_" + std::to_string(stamp) + "_"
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

// Four components with one dropped position, plus unsorted duplicates whose
// normalization is visible in both the argument and the result.
bool testPositionalErasure() {
    const std::vector<int> full = {0, 1, 2, 3, 4};
    std::vector<int> drop = {3, 1, 3, 2};
    std::vector<int> reduced;
    const std::string log = captureStdout([&]() {
        reduced = REMLReducedModel::selectComponents(full, drop);
    });
    bool ok = expectEqual(log, "", "success log");
    ok = expectIndices(drop, {1, 2, 3}, "normalized drop") && ok;
    // Positions 3, 2 and 1 address stored entries 2, 1 and 0.
    ok = expectIndices(reduced, {3, 4}, "descending erasure") && ok;
    return expectIndices(full, {0, 1, 2, 3, 4}, "full indices unchanged") && ok;
}

bool testNoncontiguousIndices() {
    const std::vector<int> full = {10, 20, 30, 40};
    std::vector<int> drop = {2};
    std::vector<int> reduced;
    const std::string log = captureStdout([&]() {
        reduced = REMLReducedModel::selectComponents(full, drop);
    });
    bool ok = expectEqual(log, "", "noncontiguous success log");
    ok = expectIndices(reduced, {10, 30, 40}, "noncontiguous erasure") && ok;
    ok = expectIndices(drop, {2}, "noncontiguous drop") && ok;
    return expectIndices(full, {10, 20, 30, 40}, "noncontiguous full unchanged")
        && ok;
}

bool testDuplicateDrops() {
    const std::vector<int> full = {5, 6, 7};
    std::vector<int> drop = {1, 1, 1};
    std::vector<int> reduced;
    const std::string log = captureStdout([&]() {
        reduced = REMLReducedModel::selectComponents(full, drop);
    });
    bool ok = expectEqual(log, "", "duplicate success log");
    ok = expectIndices(drop, {1}, "duplicate drop normalized once") && ok;
    // A second erasure at position 1 would also remove 7.
    return expectIndices(reduced, {6, 7}, "duplicate erasure once") && ok;
}

#ifndef _WIN32
bool testFatalDrops(const std::filesystem::path &directory) {
    {
        const std::vector<int> full = {0, 1};
        std::vector<int> drop = {0};
        const std::string expected =
            "Error: there is only 1 genetic variance component in the model. "
            "You can't drop the 0-th component.\n"
            "An error occurs, please check the options or data\n";
        if(!expectFatal(directory,
                        [&]() {
                            REMLReducedModel::selectComponents(full, drop);
                        },
                        expected, "zero position")) {
            return false;
        }
    }
    {
        const std::vector<int> full = {0, 1, 2};
        std::vector<int> drop = {3};
        const std::string expected =
            "Error: there are only 2 genetic variance component in the model. "
            "You can't drop the 3-th component.\n"
            "An error occurs, please check the options or data\n";
        if(!expectFatal(directory,
                        [&]() {
                            REMLReducedModel::selectComponents(full, drop);
                        },
                        expected, "residual position")) {
            return false;
        }
    }
    {
        const std::vector<int> full = {0, 1, 2};
        std::vector<int> drop = {9};
        const std::string expected =
            "Error: there are only 2 genetic variance component in the model. "
            "You can't drop the 9-th component.\n"
            "An error occurs, please check the options or data\n";
        if(!expectFatal(directory,
                        [&]() {
                            REMLReducedModel::selectComponents(full, drop);
                        },
                        expected, "out-of-range position")) {
            return false;
        }
    }
    {
        const std::vector<int> full = {0, 1, 2};
        std::vector<int> drop;
        const std::string expected =
            "Error: no component has been dropped from the model. Please check "
            "the --reml-lrt option.\n"
            "An error occurs, please check the options or data\n";
        return expectFatal(directory,
                           [&]() {
                               REMLReducedModel::selectComponents(full, drop);
                           },
                           expected, "empty drop");
    }
}
#endif

} // namespace

int main() {
    bool success = true;
    success = testPositionalErasure() && success;
    success = testNoncontiguousIndices() && success;
    success = testDuplicateDrops() && success;
#ifndef _WIN32
    TempDirectory directory;
    if(!directory.valid()) {
        std::cerr << "could not create a temporary directory" << std::endl;
        return 1;
    }
    success = testFatalDrops(directory.path) && success;
#endif
    if(!success) {
        std::cerr << "analysis.reml_component_selection failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_component_selection passed" << std::endl;
    return 0;
}
