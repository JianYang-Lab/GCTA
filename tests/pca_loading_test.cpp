#include "analysis/pca/PCALoading.h"

#include <Eigen/Dense>

#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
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

bool expect_equal(const std::string& actual, const std::string& expected,
                  const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
    return false;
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
        path_ = std::filesystem::temp_directory_path() / ("gcta_pca_loading_test_" + std::to_string(stamp) + "_" + std::to_string(process_id()));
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

bool write_file(const std::filesystem::path& path, const std::string& contents) {
    std::ofstream output(path, std::ios::binary);
    output << contents;
    return check(static_cast<bool>(output), "could not write " + path.string());
}

bool expect_values(const std::vector<double>& actual,
                   const std::vector<double>& expected,
                   const std::string& label) {
    if (!check(actual.size() == expected.size(),
               label + " size is " + std::to_string(actual.size()) + ", expected " + std::to_string(expected.size()))) {
        return false;
    }
    bool ok = true;
    for (std::size_t i = 0; i < actual.size(); i++) {
        if (actual[i] == expected[i]) continue;
        ok = check(false, label + " value " + std::to_string(i) + " is " + std::to_string(actual[i]) + ", expected " + std::to_string(expected[i]));
    }
    return ok;
}

std::string eigen_log(const std::string& path, int count) {
    return "\nReading eigenvalues from [" + path + "].\n" + std::to_string(count) + " eigenvalues are read from [" + path + "]\n";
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
bool test_align_eigenvectors() {
    const std::string label =
        std::string("align<") + (sizeof(Scalar) == 4 ? "float" : "double") + ">";

    // Keep rows are F2:B, F1:C, F1:A, which is neither the file order nor the
    // sample order. F1:C has no eigenvector record, so its sentinel column must
    // survive. GHOST:Z and F3:D are not samples. F1:A appears twice and the
    // later record must win. F2:B uses a junk value for one PC so atof gives 0.
    const std::vector<std::string> ids = {
        "F1:A", "GHOST:Z", "F2:B", "F1:A", "F3:D"};
    const std::vector<std::vector<std::string>> rows = {
        {"1.5junk", "-2.5tail", "3.5abc"},
        {"100", "200", "300"},
        {"4.25", "junk", "6.25"},
        {"7.75x", "8.75y", "9.75z"},
        {"11", "12", "13"}};
    const std::map<std::string, int> sample_rows{
        {"F2:B", 0}, {"F1:C", 1}, {"F1:A", 2}};

    const auto sentinel = static_cast<Scalar>(-9876.5);
    pca_loading::Matrix<Scalar> destination(3, 3);
    destination.setConstant(sentinel);
    Scalar* const data = destination.data();

    pca_loading::align_eigenvectors(destination, ids, rows, sample_rows);

    bool ok = check(destination.rows() == 3 && destination.cols() == 3,
                    label + " resized the destination");
    ok = check(destination.data() == data,
               label + " reallocated the destination") &&
         ok;
    const double expected_keep0[3] = {4.25, 0.0, 6.25};
    const double expected_keep2[3] = {7.75, 8.75, 9.75};
    for (int row = 0; row < 3; row++) {
        ok = check(destination(row, 0) == static_cast<Scalar>(expected_keep0[row]),
                   label + " keep row 0 differs at row " + std::to_string(row)) &&
             ok;
        ok = check(destination(row, 1) == sentinel,
                   label + " untouched column differs at row " + std::to_string(row)) &&
             ok;
        ok = check(destination(row, 2) == static_cast<Scalar>(expected_keep2[row]),
                   label + " keep row 2 differs at row " + std::to_string(row)) &&
             ok;
    }
    return ok;
}

bool test_read_eigenvalues_valid(const std::filesystem::path& directory) {
    const auto path = directory / "boundaries.txt";
    if (!write_file(path, "1e-10\n1e10\n0.5\n2\n")) return false;
    const std::string filename = path.string();
    std::ifstream input(path);
    if (!check(static_cast<bool>(input), "could not open " + filename)) {
        return false;
    }

    std::vector<double> values;
    const std::string log = capture_stdout([&]() {
        values = pca_loading::read_eigenvalues(input, 4, filename, "unused.eigenvec");
    });
    bool ok = expect_values(values, {1e-10, 1e10, 0.5, 2.0}, "boundary eigenvalues");
    ok = expect_equal(log, eigen_log(filename, 4), "boundary eigenvalue log") && ok;

    const auto extra_path = directory / "extra.txt";
    if (!write_file(extra_path, "3\n4\n5\n6\n7\n")) return false;
    const std::string extra_name = extra_path.string();
    std::ifstream extra(extra_path);
    std::vector<double> extra_values;
    const std::string extra_log = capture_stdout([&]() {
        extra_values =
            pca_loading::read_eigenvalues(extra, 3, extra_name, "unused.eigenvec");
    });
    ok = expect_values(extra_values, {3.0, 4.0, 5.0}, "extra eigenvalues") && ok;
    ok = expect_equal(extra_log, eigen_log(extra_name, 3), "extra eigenvalue log") && ok;
    double trailing = 0.0;
    extra >> trailing;
    ok = check(trailing == 6.0 && !extra.eof(),
               "readEigenvalues consumed past the expected count") &&
         ok;

    // A short stream ending in a newline makes the final extraction fail at EOF
    // before assigning d_buf, so the reused buffer keeps the previous value and
    // the count still reaches the expected number.
    const auto short_path = directory / "short.txt";
    if (!write_file(short_path, "1\n2\n")) return false;
    const std::string short_name = short_path.string();
    std::ifstream short_input(short_path);
    std::vector<double> short_values;
    const std::string short_log = capture_stdout([&]() {
        short_values = pca_loading::read_eigenvalues(
            short_input, 3, short_name, "unused.eigenvec");
    });
    ok = expect_values(short_values, {1.0, 2.0, 2.0}, "stale short eigenvalues") && ok;
    ok = expect_equal(short_log, eigen_log(short_name, 3), "stale short log") && ok;

    // The same stale fill happens without a trailing newline when the count
    // still reaches the expected number after the failed extraction.
    const auto single_path = directory / "single.txt";
    if (!write_file(single_path, "1")) return false;
    const std::string single_name = single_path.string();
    std::ifstream single_input(single_path);
    std::vector<double> single_values;
    const std::string single_log = capture_stdout([&]() {
        single_values = pca_loading::read_eigenvalues(
            single_input, 2, single_name, "unused.eigenvec");
    });
    ok = expect_values(single_values, {1.0, 1.0}, "single-value stale eigenvalues") && ok;
    ok = expect_equal(single_log, eigen_log(single_name, 2), "single-value stale log") && ok;

    const auto blank_path = directory / "blank.txt";
    if (!write_file(blank_path, "1\n\n")) return false;
    const std::string blank_name = blank_path.string();
    std::ifstream blank_input(blank_path);
    std::vector<double> blank_values;
    const std::string blank_log = capture_stdout([&]() {
        blank_values = pca_loading::read_eigenvalues(
            blank_input, 2, blank_name, "unused.eigenvec");
    });
    ok = expect_values(blank_values, {1.0, 1.0}, "blank-line stale eigenvalues") && ok;
    ok = expect_equal(blank_log, eigen_log(blank_name, 2), "blank-line stale log") && ok;

    const auto no_value_path = directory / "none.txt";
    if (!write_file(no_value_path, "not-read\n")) return false;
    const std::string no_value_name = no_value_path.string();
    std::ifstream no_value_input(no_value_path);
    std::vector<double> no_values;
    const std::string no_value_log = capture_stdout([&]() {
        no_values = pca_loading::read_eigenvalues(
            no_value_input, 0, no_value_name, "unused.eigenvec");
    });
    ok = expect_values(no_values, {}, "zero eigenvalue request") && ok;
    ok = expect_equal(no_value_log, eigen_log(no_value_name, 0), "zero eigenvalue log") && ok;
    return ok;
}

bool test_read_eigenvalues_errors(const std::filesystem::path& directory) {
#ifndef _WIN32
    {
        const auto path = directory / "below.txt";
        if (!write_file(path, "1e-10\n9.999999999e-11\n")) return false;
        const std::string filename = path.string();
        const std::string expected =
            "\nReading eigenvalues from [" + filename + "].\n"
                                                        "Error: invalid eigenvalue in the file [" +
            filename + "].\n"
                       "An error occurs, please check the options or data\n";
        if (!expect_fatal(directory, [&]() {
                            std::ifstream input(path);
                            pca_loading::read_eigenvalues(
                                input, 2, filename, "unused.eigenvec"); }, expected, "below-boundary eigenvalue")) {
            return false;
        }
    }
    {
        const auto path = directory / "above.txt";
        if (!write_file(path, "1.0000000001e10\n")) return false;
        const std::string filename = path.string();
        const std::string expected =
            "\nReading eigenvalues from [" + filename + "].\n"
                                                        "Error: invalid eigenvalue in the file [" +
            filename + "].\n"
                       "An error occurs, please check the options or data\n";
        if (!expect_fatal(directory, [&]() {
                            std::ifstream input(path);
                            pca_loading::read_eigenvalues(
                                input, 1, filename, "unused.eigenvec"); }, expected, "above-boundary eigenvalue")) {
            return false;
        }
    }
    {
        const auto path = directory / "malformed.txt";
        if (!write_file(path, "1\njunk\n")) return false;
        const std::string filename = path.string();
        const std::string expected =
            "\nReading eigenvalues from [" + filename + "].\n"
                                                        "Error: invalid eigenvalue in the file [" +
            filename + "].\n"
                       "An error occurs, please check the options or data\n";
        if (!expect_fatal(directory, [&]() {
                            std::ifstream input(path);
                            pca_loading::read_eigenvalues(
                                input, 2, filename, "unused.eigenvec"); }, expected, "malformed eigenvalue")) {
            return false;
        }
    }
    {
        const auto path = directory / "empty.txt";
        if (!write_file(path, "")) return false;
        const std::string filename = path.string();
        const std::string expected =
            "\nReading eigenvalues from [" + filename + "].\n"
                                                        "Error: invalid eigenvalue in the file [" +
            filename + "].\n"
                       "An error occurs, please check the options or data\n";
        if (!expect_fatal(directory, [&]() {
                            std::ifstream input(path);
                            pca_loading::read_eigenvalues(
                                input, 1, filename, "unused.eigenvec"); }, expected, "empty eigenvalue stream")) {
            return false;
        }
    }
    {
        // The first failed extraction still increments the count with the stale
        // value, so only a gap of more than one value reaches the inconsistency
        // check instead of the invalid-value check.
        const auto path = directory / "short-no-newline.txt";
        if (!write_file(path, "1\n2")) return false;
        const std::string filename = path.string();
        const std::string vectors = "sample.eigenvec";
        const std::string expected =
            "\nReading eigenvalues from [" + filename + "].\n"
                                                        "Error: inconsistent numbers of eigenvalues and eigenvectors in the "
                                                        "files [" +
            filename + "] and [" + vectors + "]\n"
                                             "An error occurs, please check the options or data\n";
        if (!expect_fatal(directory, [&]() {
                            std::ifstream input(path);
                            pca_loading::read_eigenvalues(
                                input, 4, filename, vectors); }, expected, "inconsistent eigenvalue count")) {
            return false;
        }
    }
    return true;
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

    if (!test_align_eigenvectors<float>() || !test_align_eigenvectors<double>() || !test_read_eigenvalues_valid(directory.path_) || !test_read_eigenvalues_errors(directory.path_)) {
        return 1;
    }

    std::cout << "analysis.pca_loading passed" << std::endl;
    return 0;
}
