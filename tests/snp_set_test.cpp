#include "individual/SnpSet.h"

#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

SnpSet::ParseResult parseText(
    const std::string& text, const std::map<std::string, int>& genotypeNameMap) {
    std::istringstream input(text);
    return SnpSet::parse(input, genotypeNameMap);
}

std::vector<std::string> readNameListText(const std::string& text) {
    std::istringstream input(text);
    return SnpSet::readNameList(input);
}

bool testTerminatorsAndOrdering() {
    const std::map<std::string, int> genotypeNameMap{{"rs1", 0}, {"rs2", 1}, {"rs3", 2}};
    const SnpSet::ParseResult result = parseText(
        "\talpha rs2\nrs1 END \n beta\trs3\nend\n", genotypeNameMap);
    return check(result.setNames == std::vector<std::string>{"alpha", "beta"},
                 "END/end set names differ") &&
           check(result.snpSets == std::vector<std::vector<std::string>>{{"rs2", "rs1"}, {"rs3"}},
                 "whitespace tokenization or candidate order differs") &&
           check(result.snpNames == std::vector<std::string>{"rs2", "rs1", "rs3"},
                 "global SNP order differs");
}

bool testPendingFinalSetIsDiscarded() {
    const std::map<std::string, int> genotypeNameMap{{"rs1", 0}, {"rs2", 1}, {"rs3", 2}};
    const SnpSet::ParseResult result = parseText(
        "complete rs1 END pending rs2 rs3", genotypeNameMap);
    return check(result.setNames == std::vector<std::string>{"complete"},
                 "pending final set name was retained") &&
           check(result.snpSets == std::vector<std::vector<std::string>>{{"rs1"}},
                 "pending final set SNPs were retained") &&
           check(result.snpNames == std::vector<std::string>{"rs1"},
                 "pending final set contributed global SNPs");
}

bool testEmptyInputAndRepeatedTerminators() {
    const std::map<std::string, int> genotypeNameMap{{"rs1", 0}, {"rs2", 1}};
    const SnpSet::ParseResult empty = parseText("", genotypeNameMap);
    const SnpSet::ParseResult terminators = parseText(" \nEND\tend END\n", genotypeNameMap);
    const SnpSet::ParseResult result = parseText(
        "END end first rs1 END END end second rs2 end", genotypeNameMap);
    return check(empty.setNames.empty() && empty.snpSets.empty() && empty.snpNames.empty(),
                 "empty input produced output") &&
           check(terminators.setNames.empty() && terminators.snpSets.empty() &&
                     terminators.snpNames.empty(),
                 "terminators with empty token buffers produced output") &&
           check(result.setNames == std::vector<std::string>{"first", "second"},
                 "repeated terminators changed set names") &&
           check(result.snpSets == std::vector<std::vector<std::string>>{{"rs1"}, {"rs2"}},
                 "repeated terminators changed set contents") &&
           check(result.snpNames == std::vector<std::string>{"rs1", "rs2"},
                 "repeated terminators changed global SNPs");
}

bool testPerSetDedupeAndUnmatchedSnps() {
    const std::map<std::string, int> genotypeNameMap{{"rs1", 0}, {"rs2", 1}};
    const SnpSet::ParseResult result = parseText(
        "set rs2 outside rs1 rs2 outside rs2 rs1 END", genotypeNameMap);
    return check(result.setNames == std::vector<std::string>{"set"},
                 "deduplicated set name differs") &&
           check(result.snpSets == std::vector<std::vector<std::string>>{{"rs2", "rs1"}},
                 "per-set dedupe or first-candidate order differs") &&
           check(result.snpNames == std::vector<std::string>{"rs2", "rs1"},
                 "an unmatched or duplicate candidate entered the global SNP list");
}

bool testEmptySetsAndDuplicateNames() {
    const std::map<std::string, int> genotypeNameMap{{"rs1", 0}, {"rs2", 1}};
    const SnpSet::ParseResult result = parseText(
        "empty END duplicate missing END duplicate rs1 END duplicate rs2 END", genotypeNameMap);
    return check(result.setNames == std::vector<std::string>{"empty", "duplicate", "duplicate", "duplicate"},
                 "empty sets or duplicate set names were not retained") &&
           check(result.snpSets == std::vector<std::vector<std::string>>{{}, {}, {"rs1"}, {"rs2"}},
                 "empty set or duplicate-name contents differ") &&
           check(result.snpNames == std::vector<std::string>{"rs1", "rs2"},
                 "empty or unmatched-only sets contributed global SNPs");
}

bool testReadNameListOrdering() {
    const std::vector<std::string> names = readNameListText("rs3\nrs1\nrs2\n");
    return check(names == std::vector<std::string>{"rs3", "rs1", "rs2"},
                 "readNameList name order differs");
}

bool testReadNameListFirstTokenOnly() {
    const std::vector<std::string> names =
        readNameListText("rs1 extra fields here\nrs2\tother\nrs3 rs4 rs5\n");
    return check(names == std::vector<std::string>{"rs1", "rs2", "rs3"},
                 "readNameList did not keep exactly the first token per line");
}

bool testReadNameListLeadingWhitespaceAndBlankLines() {
    const std::vector<std::string> names =
        readNameListText("   rs1 trailing\n\t\n \t \n\trs2\n  rs3\n");
    return check(names == std::vector<std::string>{"rs1", "rs2", "rs3"},
                 "leading whitespace or blank lines changed readNameList names");
}

bool testReadNameListFinalLineWithoutNewline() {
    const std::vector<std::string> names = readNameListText("rs1\nrs2 discarded fields");
    return check(names == std::vector<std::string>{"rs1", "rs2"},
                 "final line without newline was not read as one name");
}

bool testReadNameListEmptyInput() {
    return check(readNameListText("").empty(), "empty input produced names") &&
           check(readNameListText(" \n\t \n").empty(),
                 "whitespace-only input produced names");
}

bool testGlobalAdjacentUniqueOnly() {
    const std::map<std::string, int> genotypeNameMap{{"rs1", 0}, {"rs2", 1}};
    const SnpSet::ParseResult result = parseText(
        "one rs1 END two rs1 END three rs2 END four rs1 END five rs2 END", genotypeNameMap);
    return check(result.snpSets == std::vector<std::vector<std::string>>{
                                       {"rs1"}, {"rs1"}, {"rs2"}, {"rs1"}, {"rs2"}},
                 "global adjacent-unique test changed per-set SNPs") &&
           check(result.snpNames == std::vector<std::string>{"rs1", "rs2", "rs1", "rs2"}, "global SNPs were not limited to adjacent-duplicate removal");
}

} // namespace

int main() {
    const bool passed = testTerminatorsAndOrdering() &&
                        testPendingFinalSetIsDiscarded() &&
                        testEmptyInputAndRepeatedTerminators() &&
                        testPerSetDedupeAndUnmatchedSnps() &&
                        testEmptySetsAndDuplicateNames() &&
                        testGlobalAdjacentUniqueOnly() &&
                        testReadNameListOrdering() &&
                        testReadNameListFirstTokenOnly() &&
                        testReadNameListLeadingWhitespaceAndBlankLines() &&
                        testReadNameListFinalLineWithoutNewline() &&
                        testReadNameListEmptyInput();
    if (!passed) return 1;
    std::cout << "SnpSet tests passed" << std::endl;
    return 0;
}
