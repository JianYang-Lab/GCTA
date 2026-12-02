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

bool expectEqual(const std::string& actual, const std::string& expected,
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
std::string captureStdout(Callback callback) {
    Capture capture;
    callback();
    return stripAnsi(capture.str());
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
        path = std::filesystem::temp_directory_path() / ("gcta_pca_loading_test_" + std::to_string(stamp) + "_" + std::to_string(processId()));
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

bool writeFile(const std::filesystem::path& path, const std::string& contents) {
    std::ofstream output(path, std::ios::binary);
    output << contents;
    return check(static_cast<bool>(output), "could not write " + path.string());
}

bool expectValues(const std::vector<double>& actual,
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

std::string eigenLog(const std::string& path, int count) {
    return "\nReading eigenvalues from [" + path + "].\n" + std::to_string(count) + " eigenvalues are read from [" + path + "]\n";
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
bool testAlignEigenvectors() {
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
    const std::map<std::string, int> sampleRows{
        {"F2:B", 0}, {"F1:C", 1}, {"F1:A", 2}};

    const auto sentinel = static_cast<Scalar>(-9876.5);
    PCALoading::Matrix<Scalar> destination(3, 3);
    destination.setConstant(sentinel);
    Scalar* const data = destination.data();

    PCALoading::alignEigenvectors(destination, ids, rows, sampleRows);

    bool ok = check(destination.rows() == 3 && destination.cols() == 3,
                    label + " resized the destination");
    ok = check(destination.data() == data,
               label + " reallocated the destination") &&
         ok;
    const double expectedKeep0[3] = {4.25, 0.0, 6.25};
    const double expectedKeep2[3] = {7.75, 8.75, 9.75};
    for (int row = 0; row < 3; row++) {
        ok = check(destination(row, 0) == static_cast<Scalar>(expectedKeep0[row]),
                   label + " keep row 0 differs at row " + std::to_string(row)) &&
             ok;
        ok = check(destination(row, 1) == sentinel,
                   label + " untouched column differs at row " + std::to_string(row)) &&
             ok;
        ok = check(destination(row, 2) == static_cast<Scalar>(expectedKeep2[row]),
                   label + " keep row 2 differs at row " + std::to_string(row)) &&
             ok;
    }
    return ok;
}

bool testReadEigenvaluesValid(const std::filesystem::path& directory) {
    const auto path = directory / "boundaries.txt";
    if (!writeFile(path, "1e-10\n1e10\n0.5\n2\n")) return false;
    const std::string filename = path.string();
    std::ifstream input(path);
    if (!check(static_cast<bool>(input), "could not open " + filename)) {
        return false;
    }

    std::vector<double> values;
    const std::string log = captureStdout([&]() {
        values = PCALoading::readEigenvalues(input, 4, filename, "unused.eigenvec");
    });
    bool ok = expectValues(values, {1e-10, 1e10, 0.5, 2.0}, "boundary eigenvalues");
    ok = expectEqual(log, eigenLog(filename, 4), "boundary eigenvalue log") && ok;

    const auto extraPath = directory / "extra.txt";
    if (!writeFile(extraPath, "3\n4\n5\n6\n7\n")) return false;
    const std::string extraName = extraPath.string();
    std::ifstream extra(extraPath);
    std::vector<double> extraValues;
    const std::string extraLog = captureStdout([&]() {
        extraValues =
            PCALoading::readEigenvalues(extra, 3, extraName, "unused.eigenvec");
    });
    ok = expectValues(extraValues, {3.0, 4.0, 5.0}, "extra eigenvalues") && ok;
    ok = expectEqual(extraLog, eigenLog(extraName, 3), "extra eigenvalue log") && ok;
    double trailing = 0.0;
    extra >> trailing;
    ok = check(trailing == 6.0 && !extra.eof(),
               "readEigenvalues consumed past the expected count") &&
         ok;

    // A short stream ending in a newline makes the final extraction fail at EOF
    // before assigning d_buf, so the reused buffer keeps the previous value and
    // the count still reaches the expected number.
    const auto shortPath = directory / "short.txt";
    if (!writeFile(shortPath, "1\n2\n")) return false;
    const std::string shortName = shortPath.string();
    std::ifstream shortInput(shortPath);
    std::vector<double> shortValues;
    const std::string shortLog = captureStdout([&]() {
        shortValues = PCALoading::readEigenvalues(
            shortInput, 3, shortName, "unused.eigenvec");
    });
    ok = expectValues(shortValues, {1.0, 2.0, 2.0}, "stale short eigenvalues") && ok;
    ok = expectEqual(shortLog, eigenLog(shortName, 3), "stale short log") && ok;

    // The same stale fill happens without a trailing newline when the count
    // still reaches the expected number after the failed extraction.
    const auto singlePath = directory / "single.txt";
    if (!writeFile(singlePath, "1")) return false;
    const std::string singleName = singlePath.string();
    std::ifstream singleInput(singlePath);
    std::vector<double> singleValues;
    const std::string singleLog = captureStdout([&]() {
        singleValues = PCALoading::readEigenvalues(
            singleInput, 2, singleName, "unused.eigenvec");
    });
    ok = expectValues(singleValues, {1.0, 1.0}, "single-value stale eigenvalues") && ok;
    ok = expectEqual(singleLog, eigenLog(singleName, 2), "single-value stale log") && ok;

    const auto blankPath = directory / "blank.txt";
    if (!writeFile(blankPath, "1\n\n")) return false;
    const std::string blankName = blankPath.string();
    std::ifstream blankInput(blankPath);
    std::vector<double> blankValues;
    const std::string blankLog = captureStdout([&]() {
        blankValues = PCALoading::readEigenvalues(
            blankInput, 2, blankName, "unused.eigenvec");
    });
    ok = expectValues(blankValues, {1.0, 1.0}, "blank-line stale eigenvalues") && ok;
    ok = expectEqual(blankLog, eigenLog(blankName, 2), "blank-line stale log") && ok;

    const auto noValuePath = directory / "none.txt";
    if (!writeFile(noValuePath, "not-read\n")) return false;
    const std::string noValueName = noValuePath.string();
    std::ifstream noValueInput(noValuePath);
    std::vector<double> noValues;
    const std::string noValueLog = captureStdout([&]() {
        noValues = PCALoading::readEigenvalues(
            noValueInput, 0, noValueName, "unused.eigenvec");
    });
    ok = expectValues(noValues, {}, "zero eigenvalue request") && ok;
    ok = expectEqual(noValueLog, eigenLog(noValueName, 0), "zero eigenvalue log") && ok;
    return ok;
}

bool testReadEigenvaluesErrors(const std::filesystem::path& directory) {
#ifndef _WIN32
    {
        const auto path = directory / "below.txt";
        if (!writeFile(path, "1e-10\n9.999999999e-11\n")) return false;
        const std::string filename = path.string();
        const std::string expected =
            "\nReading eigenvalues from [" + filename + "].\n"
                                                        "Error: invalid eigenvalue in the file [" +
            filename + "].\n"
                       "An error occurs, please check the options or data\n";
        if (!expectFatal(directory, [&]() {
                            std::ifstream input(path);
                            PCALoading::readEigenvalues(
                                input, 2, filename, "unused.eigenvec"); }, expected, "below-boundary eigenvalue")) {
            return false;
        }
    }
    {
        const auto path = directory / "above.txt";
        if (!writeFile(path, "1.0000000001e10\n")) return false;
        const std::string filename = path.string();
        const std::string expected =
            "\nReading eigenvalues from [" + filename + "].\n"
                                                        "Error: invalid eigenvalue in the file [" +
            filename + "].\n"
                       "An error occurs, please check the options or data\n";
        if (!expectFatal(directory, [&]() {
                            std::ifstream input(path);
                            PCALoading::readEigenvalues(
                                input, 1, filename, "unused.eigenvec"); }, expected, "above-boundary eigenvalue")) {
            return false;
        }
    }
    {
        const auto path = directory / "malformed.txt";
        if (!writeFile(path, "1\njunk\n")) return false;
        const std::string filename = path.string();
        const std::string expected =
            "\nReading eigenvalues from [" + filename + "].\n"
                                                        "Error: invalid eigenvalue in the file [" +
            filename + "].\n"
                       "An error occurs, please check the options or data\n";
        if (!expectFatal(directory, [&]() {
                            std::ifstream input(path);
                            PCALoading::readEigenvalues(
                                input, 2, filename, "unused.eigenvec"); }, expected, "malformed eigenvalue")) {
            return false;
        }
    }
    {
        const auto path = directory / "empty.txt";
        if (!writeFile(path, "")) return false;
        const std::string filename = path.string();
        const std::string expected =
            "\nReading eigenvalues from [" + filename + "].\n"
                                                        "Error: invalid eigenvalue in the file [" +
            filename + "].\n"
                       "An error occurs, please check the options or data\n";
        if (!expectFatal(directory, [&]() {
                            std::ifstream input(path);
                            PCALoading::readEigenvalues(
                                input, 1, filename, "unused.eigenvec"); }, expected, "empty eigenvalue stream")) {
            return false;
        }
    }
    {
        // The first failed extraction still increments the count with the stale
        // value, so only a gap of more than one value reaches the inconsistency
        // check instead of the invalid-value check.
        const auto path = directory / "short-no-newline.txt";
        if (!writeFile(path, "1\n2")) return false;
        const std::string filename = path.string();
        const std::string vectors = "sample.eigenvec";
        const std::string expected =
            "\nReading eigenvalues from [" + filename + "].\n"
                                                        "Error: inconsistent numbers of eigenvalues and eigenvectors in the "
                                                        "files [" +
            filename + "] and [" + vectors + "]\n"
                                             "An error occurs, please check the options or data\n";
        if (!expectFatal(directory, [&]() {
                            std::ifstream input(path);
                            PCALoading::readEigenvalues(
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

    if (!testAlignEigenvectors<float>() || !testAlignEigenvectors<double>() || !testReadEigenvaluesValid(directory.path) || !testReadEigenvaluesErrors(directory.path)) {
        return 1;
    }

    std::cout << "analysis.pca_loading passed" << std::endl;
    return 0;
}
