#include "analysis/simulation/GWASSimulation.h"

#include <chrono>
#include <cstddef>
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

bool expectEqual(const std::string& actual, const std::string& expected,
                 const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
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
        const auto base = std::filesystem::temp_directory_path();
        const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; attempt++) {
            path = base / ("gcta_gwas_simulation_" + std::to_string(stamp) + "_" +
                           std::to_string(attempt));
            if (std::filesystem::create_directory(path)) return;
        }
        path.clear();
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
    bool valid() const {
        return !path.empty();
    }

    std::filesystem::path path;
};

bool writeFile(const std::filesystem::path& path, const std::string& contents) {
    std::ofstream output(path, std::ios::binary);
    output << contents;
    output.close();
    return check(static_cast<bool>(output), "could not write " + path.string());
}

class Capture {
  public:
    Capture() : previous(std::cout.rdbuf(output.rdbuf())) {
    }
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(previous);
    }
    std::string str() const {
        return output.str();
    }

  private:
    std::ostringstream output;
    std::streambuf* previous;
};

template <typename Callback>
std::string captureStdout(Callback callback) {
    Capture capture;
    callback();
    return capture.str();
}

std::string readingLog(const std::filesystem::path& path) {
    return "Reading a list of SNPs (as causal variants) from [" + path.string() + "].\n";
}

std::string successLogs(const std::filesystem::path& path, int count) {
    return readingLog(path) + std::to_string(count) +
           " SNPs (as causal variants) to be included from [" + path.string() + "].\n";
}

bool expectResult(const GWASSimulation::QtlFile& qtl,
                  const std::vector<std::string>& names,
                  const std::vector<int>& positions,
                  const std::vector<double>& effects,
                  const std::vector<int>& haveEffects, const std::string& label) {
    bool ok = true;
    ok = check(qtl.names == names, label + " names differ") && ok;
    ok = check(qtl.positions == positions, label + " positions differ") && ok;
    ok = check(qtl.effects == effects, label + " effects differ") && ok;
    ok = check(qtl.haveEffects == haveEffects, label + " haveEffects differ") && ok;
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
    if (waitpid(child, &status, 0) != child) return check(false, "could not wait for " + label);
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)),
                               std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    if (!check(WIFEXITED(status) && WEXITSTATUS(status) != 0, label + " was accepted")) return false;
    return expectEqual(stripAnsi(contents), expected, label + " diagnostic");
}
#endif

bool testMixedFile(const std::filesystem::path& directory) {
    const std::map<std::string, int> snpNameMap{{"rs1", 2}, {"rs2", 0}, {"rs3", 1}};
    const auto path = directory / "mixed.qtl";
    if (!writeFile(path, "rs1 0.2\nrs9 1.5\nrs2\nrs3 -0.3\n")) return false;

    GWASSimulation::QtlFile qtl;
    const std::string logs = captureStdout([&]() {
        qtl = GWASSimulation::readQtlFile(path.string(), snpNameMap);
    });
    // The known SNP without an effect is kept (legacy behavior); the unknown
    // line contributes only to haveEffects.
    bool ok = expectResult(qtl, {"rs1", "rs2", "rs3"}, {2, 0, 1}, {0.2, 0.0, -0.3},
                           {1, 1, 0, 1}, "mixed");
    ok = expectEqual(logs, successLogs(path, 3), "mixed logs") && ok;
    return ok;
}

bool testUnknownOnly(const std::filesystem::path& directory) {
    const std::map<std::string, int> snpNameMap{{"rs1", 2}};
    const auto path = directory / "unknown.qtl";
    if (!writeFile(path, "rs9 1.5\nrs8\n")) return false;

    GWASSimulation::QtlFile qtl;
    const std::string logs = captureStdout([&]() {
        qtl = GWASSimulation::readQtlFile(path.string(), snpNameMap);
    });
    bool ok = expectResult(qtl, {}, {}, {}, {1, 0}, "unknown-only");
    ok = expectEqual(logs, successLogs(path, 0), "unknown-only logs") && ok;
    return ok;
}

bool testMissingTrailingNewline(const std::filesystem::path& directory) {
    const std::map<std::string, int> snpNameMap{{"rs1", 2}, {"rs2", 0}};
    const auto path = directory / "no_newline.qtl";
    if (!writeFile(path, "rs1 0.2\nrs2 -0.1")) return false;

    GWASSimulation::QtlFile qtl;
    const std::string logs = captureStdout([&]() {
        qtl = GWASSimulation::readQtlFile(path.string(), snpNameMap);
    });
    bool ok = expectResult(qtl, {"rs1", "rs2"}, {2, 0}, {0.2, -0.1}, {1, 1},
                           "missing trailing newline");
    ok = expectEqual(logs, successLogs(path, 2), "missing trailing newline logs") && ok;
    return ok;
}

bool testBareFinalName(const std::filesystem::path& directory) {
    const std::map<std::string, int> snpNameMap{{"rs1", 2}, {"rs2", 0}};
    const auto path = directory / "bare_final.qtl";
    if (!writeFile(path, "rs1 0.2\nrs2")) return false;

    GWASSimulation::QtlFile qtl;
    const std::string logs = captureStdout([&]() {
        qtl = GWASSimulation::readQtlFile(path.string(), snpNameMap);
    });
    bool ok = expectResult(qtl, {"rs1"}, {2}, {0.2}, {1}, "bare final name");
    ok = expectEqual(logs, successLogs(path, 1), "bare final name logs") && ok;
    return ok;
}

bool testDuplicates(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const std::map<std::string, int> snpNameMap{{"rs1", 2}};
    const auto path = directory / "duplicate.qtl";
    if (!writeFile(path, "rs1 0.2\nrs1 0.3\n")) return false;
    const std::string expected = readingLog(path) +
                                 "Error: there are duplicated SNP IDs.\n"
                                 "An error occurs, please check the options or data\n";
    return expectFatal(directory, [&]() { GWASSimulation::readQtlFile(path.string(), snpNameMap); }, expected, "duplicate IDs");
#endif
}

bool testInvalidEffect(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const std::map<std::string, int> snpNameMap{{"rs1", 2}};
    const auto path = directory / "invalid_effect.qtl";
    if (!writeFile(path, "rs1 1000000\n")) return false;
    const std::string expected = readingLog(path) +
                                 "Error: invalid effect size specified for the causal variant [ 1000000].\n"
                                 "An error occurs, please check the options or data\n";
    return expectFatal(directory, [&]() { GWASSimulation::readQtlFile(path.string(), snpNameMap); }, expected, "invalid effect");
#endif
}

bool testMissingFile(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const std::map<std::string, int> snpNameMap{{"rs1", 2}};
    const auto path = directory / "absent.qtl";
    const std::string expected = "Error: cannot open the file [" + path.string() + "] to read.\n"
                                                                                   "An error occurs, please check the options or data\n";
    return expectFatal(directory, [&]() { GWASSimulation::readQtlFile(path.string(), snpNameMap); }, expected, "missing file");
#endif
}

} // namespace

int main() {
    TempDirectory temporary;
    if (!temporary.valid()) return check(false, "temporary directory creation failed");

    bool ok = true;
    ok = testMixedFile(temporary.path) && ok;
    ok = testUnknownOnly(temporary.path) && ok;
    ok = testMissingTrailingNewline(temporary.path) && ok;
    ok = testBareFinalName(temporary.path) && ok;
    ok = testDuplicates(temporary.path) && ok;
    ok = testInvalidEffect(temporary.path) && ok;
    ok = testMissingFile(temporary.path) && ok;
    return ok ? 0 : 1;
}
