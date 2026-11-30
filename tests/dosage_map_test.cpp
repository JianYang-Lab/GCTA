#include "data/io/DosageMap.h"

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

const char *const kHeaderError =
    "Error: Reading dosage data failed. Please check the format of the map file.\n"
    "An error occurs, please check the options or data\n";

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

bool checkDoubles(const std::vector<double> &actual,
                  const std::vector<double> &expected,
                  const std::string &label) {
    return check(actual == expected, label + " differ");
}

DosageMap::Mach readPlain(const std::string &contents, const std::string &filename = "plain.info") {
    std::istringstream input(contents);
    return DosageMap::readMach(input, filename);
}

DosageMap::Mach readGz(const std::string &contents, const std::string &filename = "plain.info.gz") {
    std::istringstream input(contents);
    return DosageMap::readMachGz(input, filename);
}

bool testPlainValid() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.125 0.25 0.375 0.123456789\n"
        "rsB C T 0.5 0.625 0.75 0.987654321 0.875 extra\n"
        "rsC G A 0.0001 0.0002 0.0003 1e-9\n";
    const DosageMap::Mach map = readPlain(contents);

    return checkStrings(map.snpNames, {"rsA", "rsB", "rsC"}, "SNP names") &&
        checkStrings(map.firstAlleles, {"A", "C", "G"}, "first alleles") &&
        checkStrings(map.secondAlleles, {"G", "T", "A"}, "second alleles") &&
        checkDoubles(map.rsq, {0.123456789, 0.987654321, 1e-9}, "Rsq values");
}

bool testPlainRsqHat() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq_hat\n"
        "rsD T C 0.2 0.3 0.4 0.8125\n";
    const DosageMap::Mach map = readPlain(contents);

    return checkStrings(map.snpNames, {"rsD"}, "Rsq_hat SNP names") &&
        checkStrings(map.firstAlleles, {"T"}, "Rsq_hat first alleles") &&
        checkStrings(map.secondAlleles, {"C"}, "Rsq_hat second alleles") &&
        checkDoubles(map.rsq, {0.8125}, "Rsq_hat values");
}

bool testPlainFinalRowWithoutNewline() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "rsB C T 0.5 0.6 0.7 0.8";
    const DosageMap::Mach map = readPlain(contents);

    return checkStrings(map.snpNames, {"rsA", "rsB"}, "unterminated final SNP names") &&
        checkDoubles(map.rsq, {0.4, 0.8}, "unterminated final Rsq values");
}

bool testPlainBlankLineTerminates() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "\n"
        "rsB C T 0.5 0.6 0.7 0.8\n";
    const DosageMap::Mach map = readPlain(contents);

    return checkStrings(map.snpNames, {"rsA"}, "blank-line SNP names") &&
        checkStrings(map.firstAlleles, {"A"}, "blank-line first alleles") &&
        checkStrings(map.secondAlleles, {"G"}, "blank-line second alleles") &&
        checkDoubles(map.rsq, {0.4}, "blank-line Rsq values");
}

bool testGzModeTerminatedText() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "rsB C T 0.5 0.6 0.7 0.8\n";
    const DosageMap::Mach map = readGz(contents);

    return checkStrings(map.snpNames, {"rsA", "rsB"}, "gz-mode SNP names") &&
        checkStrings(map.firstAlleles, {"A", "C"}, "gz-mode first alleles") &&
        checkStrings(map.secondAlleles, {"G", "T"}, "gz-mode second alleles") &&
        checkDoubles(map.rsq, {0.4, 0.8}, "gz-mode Rsq values");
}

bool testGzModeSkipsUnterminatedFinalRow() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "rsB C T 0.5 0.6 0.7 0.8";
    const DosageMap::Mach map = readGz(contents);

    return checkStrings(map.snpNames, {"rsA"}, "gz-mode unterminated final SNP names") &&
        checkStrings(map.firstAlleles, {"A"}, "gz-mode unterminated final first alleles") &&
        checkStrings(map.secondAlleles, {"G"}, "gz-mode unterminated final second alleles") &&
        checkDoubles(map.rsq, {0.4}, "gz-mode unterminated final Rsq values");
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

bool expectFatal(const std::function<void()> &action,
                 const std::string &expected,
                 const std::string &label) {
    static int caseIndex = 0;
    const auto path = std::filesystem::temp_directory_path() /
        ("gcta_dosage_map_" + std::to_string(getpid()) + "_" +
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

bool testFatalHeaders() {
    bool ok = true;
    ok = expectFatal([] { readPlain("SNP AL1 AL2 Freq1 MAF Quality\n"); },
                     kHeaderError, "plain six-column header") && ok;
    ok = expectFatal([] { readPlain("SNP AL1 AL2 Freq1 MAF Quality Bad\n"); },
                     kHeaderError, "plain invalid seventh label") && ok;
    ok = expectFatal([] { readGz("SNP AL1 AL2 Freq1 MAF Quality Rsq_hat\n"); },
                     kHeaderError, "gz-mode Rsq_hat header") && ok;
    ok = expectFatal([] { readPlain(""); }, kHeaderError, "empty input") && ok;
    return ok;
}

bool testFatalRows() {
    const std::string missingAllele =
        "Error: Reading dosage data failed. Please check the format of the map file.\n"
        "Error occurs in line: rsA A\n"
        "An error occurs, please check the options or data\n";
    const std::string missingQuality =
        "Error: Reading dosage data failed. Please check the format of the map file.\n"
        "Error occurs in line: rsA A G 0.1 0.2\n"
        "An error occurs, please check the options or data\n";

    bool ok = true;
    ok = expectFatal([] {
        readPlain("SNP AL1 AL2 Freq1 MAF Quality Rsq\nrsA A\n");
    }, missingAllele, "row missing an allele") && ok;
    ok = expectFatal([] {
        readPlain("SNP AL1 AL2 Freq1 MAF Quality Rsq\nrsA A G 0.1 0.2\n");
    }, missingQuality, "row missing quality") && ok;
    return ok;
}
#endif

}

int main() {
    bool ok = true;
    ok = testPlainValid() && ok;
    ok = testPlainRsqHat() && ok;
    ok = testPlainFinalRowWithoutNewline() && ok;
    ok = testPlainBlankLineTerminates() && ok;
    ok = testGzModeTerminatedText() && ok;
    ok = testGzModeSkipsUnterminatedFinalRow() && ok;
#ifndef _WIN32
    ok = testFatalHeaders() && ok;
    ok = testFatalRows() && ok;
#endif
    return ok ? 0 : 1;
}
