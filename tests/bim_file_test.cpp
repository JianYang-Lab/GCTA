#include "individual/formats/BimFile.h"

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
    int chromosome;
    const char* name;
    double distance;
    int position;
    const char* a1;
    const char* a2;
};

bool checkBim(const std::string& contents,
              const std::vector<Expected>& expected,
              const std::string& label) {
    std::istringstream input(contents);
    BimFile::Records records = BimFile::readTokenBim(input);
    bool ok = check(records.chromosomes.size() == expected.size(), label + ": chromosome count differs") &&
              check(records.snpNames.size() == expected.size(), label + ": name count differs") &&
              check(records.geneticDistances.size() == expected.size(), label + ": distance count differs") &&
              check(records.positions.size() == expected.size(), label + ": position count differs") &&
              check(records.allele1.size() == expected.size(), label + ": A1 count differs") &&
              check(records.allele2.size() == expected.size(), label + ": A2 count differs");
    for (size_t index = 0; ok && index < expected.size(); index++) {
        const Expected& row = expected[index];
        ok = check(records.chromosomes[index] == row.chromosome, label + ": chromosome differs") &&
             check(records.snpNames[index] == row.name, label + ": name differs") &&
             check(records.geneticDistances[index] == row.distance, label + ": distance differs") &&
             check(records.positions[index] == row.position, label + ": position differs") &&
             check(records.allele1[index] == row.a1, label + ": A1 differs") &&
             check(records.allele2[index] == row.a2, label + ": A2 differs");
    }
    return ok;
}

bool testRows() {
    return checkBim("1 rs1 0.5 100 a g\n2 rs2 0.1 200 A G\n",
                    {{1, "rs1", 0.5, 100, "A", "G"}, {2, "rs2", 0.1, 200, "A", "G"}},
                    "two rows") &&
           checkBim("1 rs1 0.5 100 a g", {{1, "rs1", 0.5, 100, "A", "G"}}, "unterminated row") &&
           checkBim("\n1 rs1 0.5 100 a g\n\n2 rs2 0.1 200 A G\n",
                    {{1, "rs1", 0.5, 100, "A", "G"}, {2, "rs2", 0.1, 200, "A", "G"}},
                    "blank lines") &&
           checkBim("1 rs1 0.5 -100 a g\n", {{1, "rs1", 0.5, -100, "A", "G"}}, "negative position");
}

bool testShortRows() {
    return checkBim("1 rs1\n", {{1, "rs1", 0.0, 1, "0", "0"}}, "two tokens") &&
           checkBim("1 rs1 0.5 100 a\n", {{1, "rs1", 0.5, 100, "A", "A"}}, "five tokens");
}

bool testFailedNumericTokens() {
    return checkBim("x rs1 0.5 100 a g\n", {{0, "", 0.0, 0, "0", "0"}}, "invalid chromosome") &&
           checkBim("1 rs1 0.5 100 a g extra\n",
                    {{1, "rs1", 0.5, 100, "A", "G"}, {0, "rs1", 0.5, 0, "G", "G"}},
                    "trailing non-numeric token") &&
           checkBim("1 rs1 0.5 100.5 a g\n",
                    {{1, "rs1", 0.5, 100, ".5", "A"}, {0, "rs1", 0.5, 0, "A", "A"}},
                    "decimal position");
}

bool testEmpty() {
    return checkBim("", {}, "empty input") &&
           checkBim("  \n", {}, "whitespace-only input");
}

} // namespace

int main() {
    bool ok = true;
    ok = testRows() && ok;
    ok = testShortRows() && ok;
    ok = testFailedNumericTokens() && ok;
    ok = testEmpty() && ok;
    if (!ok) return 1;
    std::cout << "bim_file tests passed" << std::endl;
    return 0;
}
