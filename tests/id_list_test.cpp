#include "individual/formats/IdList.h"

#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool checkIds(const std::string& contents,
              const std::vector<std::string>& expected,
              const std::string& label) {
    std::istringstream input(contents);
    return check(IdList::readIndividualList(input) == expected, label + " differ");
}

bool testPairs() {
    return checkIds("F1 I1\nF2 I2\n", {"F1:I1", "F2:I2"}, "pairs") &&
           checkIds("F1 I1", {"F1:I1"}, "unterminated last pair") &&
           checkIds("F1 I1 ", {"F1:I1"}, "trailing space") &&
           checkIds("F1\tI1\n", {"F1:I1"}, "tab separator") &&
           checkIds("F1    I1\n", {"F1:I1"}, "multiple spaces") &&
           checkIds("\nF1 I1\n", {"F1:I1"}, "leading blank line") &&
           checkIds("F1 I1\n\nF2 I2\n", {"F1:I1", "F2:I2"}, "blank line between pairs") &&
           checkIds("F1 I1\r\nF2 I2\r\n", {"F1:I1", "F2:I2"}, "CRLF line endings");
}

bool testOnePairPerLine() {
    return checkIds("F1 I1 F2 I2\n", {"F1:I1"}, "two pairs on one line") &&
           checkIds("F1 I1 extra\n", {"F1:I1"}, "extra columns");
}

bool testLoneToken() {
    return checkIds("F1 I1\nF2", {"F1:I1"}, "lone token at EOF") &&
           checkIds("F1 I1\nF2 ", {"F1:I1", "F2:F2"}, "lone token before trailing space") &&
           checkIds("F1 I1\nF2\n", {"F1:I1", "F2:F2"}, "lone token before newline");
}

bool testEmpty() {
    return checkIds("", {}, "empty input") &&
           checkIds("   \n\t\n", {}, "whitespace-only input");
}

bool testDuplicates() {
    return checkIds("F1 I1\nF1 I1\n", {"F1:I1", "F1:I1"}, "duplicate pairs");
}

bool checkPrefixes(const std::string& contents,
                   const std::vector<std::string>& expected,
                   const std::string& label) {
    std::istringstream input(contents);
    return check(IdList::readFilePrefixes(input) == expected, label + " differ");
}

bool testPrefixes() {
    return checkPrefixes("part0\npart1\n", {"part0", "part1"}, "file prefixes") &&
           checkPrefixes("part0\n\npart1\n", {"part0", "part1"}, "blank lines skipped") &&
           checkPrefixes("", {}, "empty input") &&
           checkPrefixes("part0", {"part0"}, "unterminated line") &&
           checkPrefixes("  \n", {"  "}, "whitespace-only line kept");
}

} // namespace

int main() {
    bool ok = true;
    ok = testPairs() && ok;
    ok = testOnePairPerLine() && ok;
    ok = testLoneToken() && ok;
    ok = testEmpty() && ok;
    ok = testDuplicates() && ok;
    ok = testPrefixes() && ok;
    if (!ok) return 1;
    std::cout << "id_list tests passed" << std::endl;
    return 0;
}
