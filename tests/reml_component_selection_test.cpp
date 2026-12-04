#include "analysis/reml/REMLReducedModel.h"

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

std::string indices(const std::vector<int>& values) {
    std::ostringstream stream;
    stream << "[";
    for (std::size_t i = 0; i < values.size(); i++) {
        if (i > 0) stream << ", ";
        stream << values[i];
    }
    stream << "]";
    return stream.str();
}

bool expect_indices(const std::vector<int>& actual,
                    const std::vector<int>& expected, const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs: expected " << indices(expected)
              << ", actual " << indices(actual) << std::endl;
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
        path_ = std::filesystem::temp_directory_path() / ("gcta_reml_component_selection_test_" + std::to_string(stamp) + "_" + std::to_string(process_id()));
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

// Four components with one dropped position, plus unsorted duplicates whose
// normalization is visible in both the argument and the result.
bool test_positional_erasure() {
    const std::vector<int> full = {0, 1, 2, 3, 4};
    std::vector<int> drop = {3, 1, 3, 2};
    std::vector<int> reduced;
    const std::string log = capture_stdout([&]() {
        reduced = reml_reduced_model::select_components(full, drop);
    });
    bool ok = expect_equal(log, "", "success log");
    ok = expect_indices(drop, {1, 2, 3}, "normalized drop") && ok;
    // Positions 3, 2 and 1 address stored entries 2, 1 and 0.
    ok = expect_indices(reduced, {3, 4}, "descending erasure") && ok;
    return expect_indices(full, {0, 1, 2, 3, 4}, "full indices unchanged") && ok;
}

bool test_noncontiguous_indices() {
    const std::vector<int> full = {10, 20, 30, 40};
    std::vector<int> drop = {2};
    std::vector<int> reduced;
    const std::string log = capture_stdout([&]() {
        reduced = reml_reduced_model::select_components(full, drop);
    });
    bool ok = expect_equal(log, "", "noncontiguous success log");
    ok = expect_indices(reduced, {10, 30, 40}, "noncontiguous erasure") && ok;
    ok = expect_indices(drop, {2}, "noncontiguous drop") && ok;
    return expect_indices(full, {10, 20, 30, 40}, "noncontiguous full unchanged") && ok;
}

bool test_duplicate_drops() {
    const std::vector<int> full = {5, 6, 7};
    std::vector<int> drop = {1, 1, 1};
    std::vector<int> reduced;
    const std::string log = capture_stdout([&]() {
        reduced = reml_reduced_model::select_components(full, drop);
    });
    bool ok = expect_equal(log, "", "duplicate success log");
    ok = expect_indices(drop, {1}, "duplicate drop normalized once") && ok;
    // A second erasure at position 1 would also remove 7.
    return expect_indices(reduced, {6, 7}, "duplicate erasure once") && ok;
}

#ifndef _WIN32
bool test_fatal_drops(const std::filesystem::path& directory) {
    {
        const std::vector<int> full = {0, 1};
        std::vector<int> drop = {0};
        const std::string expected =
            "Error: there is only 1 genetic variance component in the model. "
            "You can't drop the 0-th component.\n"
            "An error occurs, please check the options or data\n";
        if (!expect_fatal(directory, [&]() { reml_reduced_model::select_components(full, drop); }, expected, "zero position")) {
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
        if (!expect_fatal(directory, [&]() { reml_reduced_model::select_components(full, drop); }, expected, "residual position")) {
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
        if (!expect_fatal(directory, [&]() { reml_reduced_model::select_components(full, drop); }, expected, "out-of-range position")) {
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
        return expect_fatal(directory, [&]() { reml_reduced_model::select_components(full, drop); }, expected, "empty drop");
    }
}
#endif

} // namespace

int main() {
    bool success = true;
    success = test_positional_erasure() && success;
    success = test_noncontiguous_indices() && success;
    success = test_duplicate_drops() && success;
#ifndef _WIN32
    TempDirectory directory;
    if (!directory.valid()) {
        std::cerr << "could not create a temporary directory" << std::endl;
        return 1;
    }
    success = test_fatal_drops(directory.path_) && success;
#endif
    if (!success) {
        std::cerr << "analysis.reml_component_selection failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_component_selection passed" << std::endl;
    return 0;
}
