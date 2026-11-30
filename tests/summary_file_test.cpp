#include "data/io/SummaryFile.h"

#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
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

bool checkStrings(const std::vector<std::string> &actual,
                  const std::vector<std::string> &expected,
                  const std::string &label) {
    return check(actual == expected, label + " differ");
}

bool checkMap(const std::map<std::string, int> &actual,
              const std::map<std::string, int> &expected,
              const std::string &label) {
    return check(actual == expected, label + " differ");
}

std::vector<std::string> readTxt(const std::string &contents,
                                 std::map<std::string, int> &snpNameMap,
                                 double threshold,
                                 const std::string &filename = "summary.ma") {
    std::istringstream input(contents);
    return SummaryFile::readSnpListTxt(input, filename, snpNameMap, threshold);
}

std::vector<std::string> readGz(const std::string &contents,
                                std::map<std::string, int> &snpNameMap,
                                double threshold,
                                const std::string &filename = "summary.ma.gz") {
    std::istringstream input(contents);
    return SummaryFile::readSnpListGz(input, filename, snpNameMap, threshold);
}

bool testTxtRows() {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100\n"
        "rs2 A G 0.2 0.2 0.3 0.5 100\n"
        "rs1 A G 0.1 0.2 0.3 0.001 100\n"
        "rs3 A G 0.3 0.2 0.3 0.2 100\n";
    std::map<std::string, int> snpNameMap = {{"rs0", 7}, {"rs2", 3}};
    const std::vector<std::string> snpList = readTxt(contents, snpNameMap, 0.05);

    return checkStrings(snpList, {"rs1", "rs2", "rs1", "rs3"}, "txt SNP list") &&
        checkMap(snpNameMap, {{"rs0", 7}, {"rs1", 2}, {"rs2", 3}}, "txt SNP map");
}

bool testTxtMissingValues() {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rsDot A G 0.1 0.2 0.3 . 100\n"
        "rsNA A G 0.1 0.2 0.3 NA 100\n"
        "rsNAN A G 0.1 0.2 0.3 NAN 100\n"
        "rsPrefix A G 0.1 0.2 0.3 0.02junk 100\n"
        "rsExponent A G 0.1 0.2 0.3 1e-3tail 100\n";
    std::map<std::string, int> snpNameMap;
    const std::vector<std::string> snpList = readTxt(contents, snpNameMap, 0.05);

    return checkStrings(snpList,
                        {"rsDot", "rsNA", "rsNAN", "rsPrefix", "rsExponent"},
                        "txt missing-value SNP list") &&
        checkMap(snpNameMap, {{"rsPrefix", 0}, {"rsExponent", 1}},
                 "txt missing-value SNP map");
}

bool testTxtHeaderOnly() {
    std::map<std::string, int> snpNameMap = {{"rs0", 4}};
    const std::vector<std::string> snpList =
        readTxt("SNP A1 A2 freq b se p N\n", snpNameMap, 0.05);

    return checkStrings(snpList, {}, "txt header-only SNP list") &&
        checkMap(snpNameMap, {{"rs0", 4}}, "txt header-only SNP map");
}

bool testGzRows() {
    const std::string contents =
        "SNP A1 A2 freq b se p N extra\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100 trailing\n"
        "rs2 A G 0.2 0.2 0.3 0.5 100 extra\n"
        "rs3 A G 0.3 0.2 0.3 0.001 100\n"
        "rs1 A G 0.1 0.2 0.3 0.0001 100\n"
        "rsDot A G 0.1 0.2 0.3 . 100\n";
    std::map<std::string, int> snpNameMap = {{"rs0", 7}};
    const std::vector<std::string> snpList = readGz(contents, snpNameMap, 0.05);

    return checkStrings(snpList, {"rs1", "rs2", "rs3", "rs1", "rsDot"},
                        "gz SNP list") &&
        checkMap(snpNameMap, {{"rs0", 7}, {"rs1", 1}, {"rs3", 2}},
                 "gz SNP map");
}

bool testGzSkipsUnterminatedFinalRow() {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100\n"
        "rs2 A G 0.2 0.2 0.3 0.02 100";
    std::map<std::string, int> snpNameMap;
    const std::vector<std::string> snpList = readGz(contents, snpNameMap, 0.05);

    return checkStrings(snpList, {"rs1"}, "gz unterminated SNP list") &&
        checkMap(snpNameMap, {{"rs1", 0}}, "gz unterminated SNP map");
}

bool testGzOverlongRowStopsSilently() {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100\n"
        "rs2 " + std::string(1200, 'x') + "\n"
        "rs3 A G 0.3 0.2 0.3 0.02 100\n";
    std::map<std::string, int> snpNameMap;
    const std::vector<std::string> snpList = readGz(contents, snpNameMap, 0.05);

    return checkStrings(snpList, {"rs1"}, "gz overlong SNP list") &&
        checkMap(snpNameMap, {{"rs1", 0}}, "gz overlong SNP map");
}

bool testGzHeaderOnly() {
    std::map<std::string, int> snpNameMap = {{"rs0", 4}};
    const std::vector<std::string> snpList =
        readGz("SNP A1 A2 freq b se p N\n", snpNameMap, 0.05);

    return checkStrings(snpList, {}, "gz header-only SNP list") &&
        checkMap(snpNameMap, {{"rs0", 4}}, "gz header-only SNP map");
}

#ifndef _WIN32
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

std::string txtFatal(const std::string &filename, int lineNumber) {
    return "Error: the GWAS summary data file [" + filename +
        "] should be in GCTA-COJO format, line " + std::to_string(lineNumber) + ".\n"
        "An error occurs, please check the options or data\n";
}

std::string gzFatal(const std::string &filename, int lineNumber, const std::string &row) {
    return "Error: Failed to read [" + filename + "]. An error occurs in line " +
        std::to_string(lineNumber) + "," + row + "\n"
        "An error occurs, please check the options or data\n";
}

bool expectFatal(const std::function<void()> &action,
                 const std::string &expected,
                 const std::string &label) {
    static int caseIndex = 0;
    const auto path = std::filesystem::temp_directory_path() /
        ("gcta_summary_file_" + std::to_string(getpid()) + "_" +
         std::to_string(caseIndex++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    if(child < 0) return check(false, "could not fork " + label);
    if(child == 0) {
        if(!freopen(path.c_str(), "w", stdout)) _exit(2);
        action();
        _exit(0);
    }

    int status = 0;
    if(waitpid(child, &status, 0) != child) return check(false, "could not wait for " + label);
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)),
                               std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    if(!check(WIFEXITED(status) && WEXITSTATUS(status) != 0, label + " was accepted")) return false;
    if(stripAnsi(contents) == expected) return true;
    std::cerr << label << " diagnostic differs\nexpected:\n[" << expected
              << "]\nactual:\n[" << stripAnsi(contents) << "]" << std::endl;
    return false;
}

bool testFatalTxtRows() {
    bool ok = true;
    ok = expectFatal([] {
        std::map<std::string, int> snpNameMap;
        readTxt("SNP A1 A2 freq b se p N\nrs1 A G 0.1 0.2 0.3 100\n",
                snpNameMap, 0.05);
    }, txtFatal("summary.ma", 2), "txt seven-field row") && ok;
    ok = expectFatal([] {
        std::map<std::string, int> snpNameMap;
        readTxt("SNP A1 A2 freq b se p N\nrs1 A G 0.1 0.2 0.3 0.01 100 extra\n",
                snpNameMap, 0.05);
    }, txtFatal("summary.ma", 2), "txt nine-field row") && ok;
    ok = expectFatal([] {
        std::map<std::string, int> snpNameMap;
        readTxt("SNP A1 A2 freq b se p N extra\n", snpNameMap, 0.05);
    }, txtFatal("summary.ma", 1), "txt nine-field header") && ok;
    return ok;
}

bool testFatalGzRows() {
    bool ok = true;
    ok = expectFatal([] {
        std::map<std::string, int> snpNameMap;
        readGz("SNP A1 A2 freq b se p N\nrs1 A G 0.1 0.2 0.3\n",
               snpNameMap, 0.05);
    }, gzFatal("summary.ma.gz", 2, "rs1 A G 0.1 0.2 0.3"), "gz row missing p-value") && ok;
    ok = expectFatal([] {
        std::map<std::string, int> snpNameMap;
        readGz("SNP A1 A2 freq b se p N\nrs1\n", snpNameMap, 0.05);
    }, gzFatal("summary.ma.gz", 2, "rs1"), "gz row missing five tokens") && ok;
    return ok;
}
#endif

}

int main() {
    bool ok = true;
    ok = testTxtRows() && ok;
    ok = testTxtMissingValues() && ok;
    ok = testTxtHeaderOnly() && ok;
    ok = testGzRows() && ok;
    ok = testGzSkipsUnterminatedFinalRow() && ok;
    ok = testGzOverlongRowStopsSilently() && ok;
    ok = testGzHeaderOnly() && ok;
#ifndef _WIN32
    ok = testFatalTxtRows() && ok;
    ok = testFatalGzRows() && ok;
#endif
    return ok ? 0 : 1;
}
