#include "data/individual/formats/BimFile.h"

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
    int chromosome_;
    const char* name_;
    double distance_;
    int position_;
    const char* a1_;
    const char* a2_;
};

bool check_bim(const std::string& contents,
               const std::vector<Expected>& expected,
               const std::string& label) {
    std::istringstream input(contents);
    bim_file::Records records = bim_file::read_token_bim(input);
    bool ok = check(records.chromosomes_.size() == expected.size(), label + ": chromosome count differs") &&
              check(records.snp_names_.size() == expected.size(), label + ": name count differs") &&
              check(records.genetic_distances_.size() == expected.size(), label + ": distance count differs") &&
              check(records.positions_.size() == expected.size(), label + ": position count differs") &&
              check(records.allele1_.size() == expected.size(), label + ": A1 count differs") &&
              check(records.allele2_.size() == expected.size(), label + ": A2 count differs");
    for (size_t index = 0; ok && index < expected.size(); index++) {
        const Expected& row = expected[index];
        ok = check(records.chromosomes_[index] == row.chromosome_, label + ": chromosome differs") &&
             check(records.snp_names_[index] == row.name_, label + ": name differs") &&
             check(records.genetic_distances_[index] == row.distance_, label + ": distance differs") &&
             check(records.positions_[index] == row.position_, label + ": position differs") &&
             check(records.allele1_[index] == row.a1_, label + ": A1 differs") &&
             check(records.allele2_[index] == row.a2_, label + ": A2 differs");
    }
    return ok;
}

bool test_rows() {
    return check_bim("1 rs1 0.5 100 a g\n2 rs2 0.1 200 A G\n",
                     {{1, "rs1", 0.5, 100, "A", "G"}, {2, "rs2", 0.1, 200, "A", "G"}},
                     "two rows") &&
           check_bim("1 rs1 0.5 100 a g", {{1, "rs1", 0.5, 100, "A", "G"}}, "unterminated row") &&
           check_bim("\n1 rs1 0.5 100 a g\n\n2 rs2 0.1 200 A G\n",
                     {{1, "rs1", 0.5, 100, "A", "G"}, {2, "rs2", 0.1, 200, "A", "G"}},
                     "blank lines") &&
           check_bim("1 rs1 0.5 -100 a g\n", {{1, "rs1", 0.5, -100, "A", "G"}}, "negative position");
}

bool test_short_rows() {
    return check_bim("1 rs1\n", {{1, "rs1", 0.0, 1, "0", "0"}}, "two tokens") &&
           check_bim("1 rs1 0.5 100 a\n", {{1, "rs1", 0.5, 100, "A", "A"}}, "five tokens");
}

bool test_failed_numeric_tokens() {
    return check_bim("x rs1 0.5 100 a g\n", {{0, "", 0.0, 0, "0", "0"}}, "invalid chromosome") &&
           check_bim("1 rs1 0.5 100 a g extra\n",
                     {{1, "rs1", 0.5, 100, "A", "G"}, {0, "rs1", 0.5, 0, "G", "G"}},
                     "trailing non-numeric token") &&
           check_bim("1 rs1 0.5 100.5 a g\n",
                     {{1, "rs1", 0.5, 100, ".5", "A"}, {0, "rs1", 0.5, 0, "A", "A"}},
                     "decimal position");
}

bool test_empty() {
    return check_bim("", {}, "empty input") &&
           check_bim("  \n", {}, "whitespace-only input");
}

} // namespace

int main() {
    bool ok = true;
    ok = test_rows() && ok;
    ok = test_short_rows() && ok;
    ok = test_failed_numeric_tokens() && ok;
    ok = test_empty() && ok;
    if (!ok) return 1;
    std::cout << "bim_file tests passed" << std::endl;
    return 0;
}
