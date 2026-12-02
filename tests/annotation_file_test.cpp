#include "individual/formats/AnnotationFile.h"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
#include <sched.h>
#include <sstream>
#include <cstdlib>
#include <string>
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

bool testSexCodes() {
    const std::map<std::string, int> idMap{{"F1:I0", 0}, {"F1:I1", 1}};
    std::istringstream input("F1 I0 M\nF1 I1 2\nF9 I9 M\n");
    std::vector<int> sex(2, 0);
    const int count = AnnotationFile::readSexCodes(input, idMap, {0, 1}, 2, sex, "sex.txt");
    return check(count == 2, "sex update count differs") &&
           check(sex[0] == 1 && sex[1] == 2, "sex codes differ");
}

bool testSexCodesUnknownIndividual() {
    const std::map<std::string, int> idMap{{"F1:I0", 0}};
    std::istringstream input("F9 I9 M\nF1 I0 F\n");
    std::vector<int> sex(1, 0);
    const int count = AnnotationFile::readSexCodes(input, idMap, {0}, 1, sex, "sex.txt");
    return check(count == 1, "unknown individual was counted") &&
           check(sex[0] == 2, "known individual was not applied");
}

bool testRefAlleles() {
    const std::map<std::string, int> snpNameMap{{"rs1", 0}, {"rs2", 1}};
    std::istringstream input("rs1 A\nrs2 T\n");
    std::vector<std::string> refA{"T", "A"}, otherA{"A", "T"};
    const int count = AnnotationFile::readRefAlleles(
        input, snpNameMap, {"A", "A"}, {"T", "T"}, refA, otherA);
    return check(count == 2, "reference allele count differs") &&
           check(refA[0] == "A" && otherA[0] == "T", "first allele pair differs") &&
           check(refA[1] == "T" && otherA[1] == "A", "second allele pair differs");
}

bool testRefAllelesUnknownSnp() {
    const std::map<std::string, int> snpNameMap{{"rs1", 0}};
    std::istringstream input("rsX A\nrs1 A\n");
    std::vector<std::string> refA{"T"}, otherA{"A"};
    const int count = AnnotationFile::readRefAlleles(
        input, snpNameMap, {"A"}, {"T"}, refA, otherA);
    return check(count == 1, "unknown SNP was counted") &&
           check(refA[0] == "A" && otherA[0] == "T", "known SNP was not applied");
}

bool testFrequencies() {
    const std::map<std::string, int> snpNameMap{{"rs1", 0}, {"rs2", 1}};
    std::istringstream input("rs1 A 0.25\nrs2 T 0.75\n");
    std::vector<double> mu{9.0, 9.0};
    const int count = AnnotationFile::readFrequencies(
        input, snpNameMap, {"A", "T"}, {"T", "A"}, {"A", "A"}, mu, 2);
    return check(count == 2, "frequency count differs") &&
           check(mu[0] == 0.5, "matching allele mu differs") &&
           check(mu[1] == 0.5, "flipped allele mu differs");
}

bool testFrequenciesClearsMu() {
    const std::map<std::string, int> snpNameMap{{"rs1", 0}, {"rs2", 1}};
    std::istringstream input("rs1 A 0.25\n");
    std::vector<double> mu{9.0, 9.0};
    AnnotationFile::readFrequencies(
        input, snpNameMap, {"A", "T"}, {"T", "A"}, {"A", "A"}, mu, 2);
    return check(mu[0] == 0.5 && mu[1] == 0.0, "mu was not cleared before update");
}

bool testFrequenciesUnknownSnp() {
    const std::map<std::string, int> snpNameMap{{"rs1", 0}};
    std::istringstream input("rsX A 0.5\nrs1 A 0.25\n");
    std::vector<double> mu{9.0};
    const int count = AnnotationFile::readFrequencies(
        input, snpNameMap, {"A"}, {"T"}, {"A"}, mu, 1);
    return check(count == 1, "unknown SNP was counted") &&
           check(mu[0] == 0.5, "known SNP mu differs");
}

#ifndef _WIN32

bool expectFatal(const std::function<void()>& action,
                 const std::string& expected, const std::string& label) {
    const auto path = std::filesystem::temp_directory_path() /
                      ("gcta_annotation_" + std::to_string(getpid()) + "_" + label + ".out");
    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        if (!freopen(path.c_str(), "w", stderr)) _exit(2);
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
    if (contents.find(expected) != std::string::npos) return true;
    std::cerr << label << " diagnostic differs\nexpected to contain:\n[" << expected
              << "]\nactual:\n[" << contents << "]" << std::endl;
    return false;
}

bool testFatalErrors() {
    bool ok = true;
    ok = expectFatal([] {
             const std::map<std::string, int> idMap{{"F1:I0", 0}};
             std::istringstream input("F1 I0 X\n");
             std::vector<int> sex(1);
             AnnotationFile::readSexCodes(input, idMap, {0}, 1, sex, "sex.txt");
         },
                     "unrecognized sex code: \"F1 I0 X\" in [sex.txt].", "bad sex code") &&
         ok;
    ok = expectFatal([] {
             const std::map<std::string, int> idMap{{"F1:I0", 0}, {"F1:I1", 1}};
             std::istringstream input("F1 I0 M\n");
             std::vector<int> sex(2);
             AnnotationFile::readSexCodes(input, idMap, {1}, 2, sex, "sex.txt");
         },
                     "the sex information for all of the included individuals should be updated.", "incomplete sex update") &&
         ok;
    ok = expectFatal([] {
             const std::map<std::string, int> snpNameMap{{"rs1", 0}};
             std::istringstream input("rs1 G\n");
             std::vector<std::string> refA{"A"}, otherA{"T"};
             AnnotationFile::readRefAlleles(input, snpNameMap, {"A"}, {"T"}, refA, otherA);
         },
                     "invalid reference allele for SNP \"rs1\".", "bad reference allele") &&
         ok;
    ok = expectFatal([] {
             const std::map<std::string, int> snpNameMap{{"rs1", 0}};
             std::istringstream input("rs1 A 1.5\n");
             std::vector<double> mu(1);
             AnnotationFile::readFrequencies(input, snpNameMap, {"A"}, {"T"}, {"A"}, mu, 1);
         },
                     "invalid value of allele frequency for the SNP rs1.", "out-of-range frequency") &&
         ok;
    ok = expectFatal([] {
             const std::map<std::string, int> snpNameMap{{"rs1", 0}};
             std::istringstream input("rs1 G 0.5\n");
             std::vector<double> mu(1);
             AnnotationFile::readFrequencies(input, snpNameMap, {"A"}, {"T"}, {"A"}, mu, 1);
         },
                     "Invalid allele type \"G\" for the SNP rs1.", "bad frequency allele") &&
         ok;
    return ok;
}

#endif

} // namespace

int main() {
    bool ok = true;
    ok = testSexCodes() && ok;
    ok = testSexCodesUnknownIndividual() && ok;
    ok = testRefAlleles() && ok;
    ok = testRefAllelesUnknownSnp() && ok;
    ok = testFrequencies() && ok;
    ok = testFrequenciesClearsMu() && ok;
    ok = testFrequenciesUnknownSnp() && ok;
#ifndef _WIN32
    ok = testFatalErrors() && ok;
#endif
    if (!ok) return 1;
    std::cout << "annotation_file tests passed" << std::endl;
    return 0;
}
