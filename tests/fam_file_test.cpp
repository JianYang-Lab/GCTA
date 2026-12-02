#include "individual/formats/FamFile.h"

#include <cstddef>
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

struct Expected {
    const char* fid;
    const char* pid;
    const char* fa;
    const char* mo;
    int sex;
    double pheno;
};

bool checkFam(const std::string& contents,
              const std::vector<Expected>& expected,
              const std::string& label) {
    std::istringstream input(contents);
    FamFile::Records records = FamFile::readTokenFam(input);
    bool ok = check(records.familyIds.size() == expected.size(), label + ": row count differs") &&
              check(records.individualIds.size() == expected.size(), label + ": IID count differs") &&
              check(records.fatherIds.size() == expected.size(), label + ": father count differs") &&
              check(records.motherIds.size() == expected.size(), label + ": mother count differs") &&
              check(records.sexes.size() == expected.size(), label + ": sex count differs") &&
              check(records.phenotypes.size() == expected.size(), label + ": phenotype count differs");
    for (size_t index = 0; ok && index < expected.size(); index++) {
        const Expected& row = expected[index];
        ok = check(records.familyIds[index] == row.fid, label + ": FID differs") &&
             check(records.individualIds[index] == row.pid, label + ": IID differs") &&
             check(records.fatherIds[index] == row.fa, label + ": father differs") &&
             check(records.motherIds[index] == row.mo, label + ": mother differs") &&
             check(records.sexes[index] == row.sex, label + ": sex differs") &&
             check(records.phenotypes[index] == row.pheno, label + ": phenotype differs");
    }
    return ok;
}

bool testRows() {
    return checkFam("F1 I1 0 0 1 2\nF2 I2 0 0 2 3\n",
                    {{"F1", "I1", "0", "0", 1, 2.0}, {"F2", "I2", "0", "0", 2, 3.0}},
                    "two rows") &&
           checkFam("F1 I1 0 0 1 2", {{"F1", "I1", "0", "0", 1, 2.0}}, "unterminated row") &&
           checkFam("F1\tI1\t0\t0\t1\t2\n", {{"F1", "I1", "0", "0", 1, 2.0}}, "tab separated") &&
           checkFam("F1 I1 0 0 1 2\r\n", {{"F1", "I1", "0", "0", 1, 2.0}}, "CRLF") &&
           checkFam("\nF1 I1 0 0 1 2\n\nF2 I2 0 0 2 3\n",
                    {{"F1", "I1", "0", "0", 1, 2.0}, {"F2", "I2", "0", "0", 2, 3.0}},
                    "blank lines") &&
           checkFam("F1 I1 0 0 1 2 F2 I2 0 0 2 3\n",
                    {{"F1", "I1", "0", "0", 1, 2.0}, {"F2", "I2", "0", "0", 2, 3.0}},
                    "two rows on one line");
}

bool testAtoiSemantics() {
    return checkFam("F1 I1 0 0 1 2.9\n", {{"F1", "I1", "0", "0", 1, 2.0}},
                    "decimal phenotype truncated") &&
           checkFam("F1 I1 0 0 1 NA\n", {{"F1", "I1", "0", "0", 1, 0.0}},
                    "non-numeric phenotype") &&
           checkFam("F1 I1 0 0 -9 -9\n", {{"F1", "I1", "0", "0", -9, -9.0}},
                    "missing sentinel");
}

bool testShortRows() {
    return checkFam("F1 I1 0\n", {{"F1", "I1", "0", "0", 0, 0.0}}, "three tokens") &&
           checkFam("F1 I1 0 \n", {{"F1", "I1", "0", "0", 0, 0.0}}, "three tokens trailing space") &&
           checkFam("F1 I1 0 0 1\n", {{"F1", "I1", "0", "0", 1, 1.0}}, "five tokens") &&
           checkFam("F1 I1 0 0 1 \n", {{"F1", "I1", "0", "0", 1, 1.0}},
                    "five tokens trailing space");
}

bool testExtraTokens() {
    return checkFam("F1 I1 0 0 1 2 extra\n",
                    {{"F1", "I1", "0", "0", 1, 2.0}, {"extra", "extra", "extra", "extra", 0, 0.0}},
                    "trailing token starts another row");
}

bool testEmpty() {
    return checkFam("", {}, "empty input") &&
           checkFam("   \n", {}, "whitespace-only input");
}

} // namespace

int main() {
    bool ok = true;
    ok = testRows() && ok;
    ok = testAtoiSemantics() && ok;
    ok = testShortRows() && ok;
    ok = testExtraTokens() && ok;
    ok = testEmpty() && ok;
    if (!ok) return 1;
    std::cout << "fam_file tests passed" << std::endl;
    return 0;
}
