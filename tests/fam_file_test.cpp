#include "data/individual/formats/FamFile.h"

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
    const char* fid_;
    const char* pid_;
    const char* fa_;
    const char* mo_;
    int sex_;
    double pheno_;
};

bool check_fam(const std::string& contents,
               const std::vector<Expected>& expected,
               const std::string& label) {
    std::istringstream input(contents);
    fam_file::Records records = fam_file::read_token_fam(input);
    bool ok = check(records.family_ids_.size() == expected.size(), label + ": row count differs") &&
              check(records.individual_ids_.size() == expected.size(), label + ": IID count differs") &&
              check(records.father_ids_.size() == expected.size(), label + ": father count differs") &&
              check(records.mother_ids_.size() == expected.size(), label + ": mother count differs") &&
              check(records.sexes_.size() == expected.size(), label + ": sex count differs") &&
              check(records.phenotypes_.size() == expected.size(), label + ": phenotype count differs");
    for (size_t index = 0; ok && index < expected.size(); index++) {
        const Expected& row = expected[index];
        ok = check(records.family_ids_[index] == row.fid_, label + ": FID differs") &&
             check(records.individual_ids_[index] == row.pid_, label + ": IID differs") &&
             check(records.father_ids_[index] == row.fa_, label + ": father differs") &&
             check(records.mother_ids_[index] == row.mo_, label + ": mother differs") &&
             check(records.sexes_[index] == row.sex_, label + ": sex differs") &&
             check(records.phenotypes_[index] == row.pheno_, label + ": phenotype differs");
    }
    return ok;
}

bool test_rows() {
    return check_fam("F1 I1 0 0 1 2\nF2 I2 0 0 2 3\n",
                     {{"F1", "I1", "0", "0", 1, 2.0}, {"F2", "I2", "0", "0", 2, 3.0}},
                     "two rows") &&
           check_fam("F1 I1 0 0 1 2", {{"F1", "I1", "0", "0", 1, 2.0}}, "unterminated row") &&
           check_fam("F1\tI1\t0\t0\t1\t2\n", {{"F1", "I1", "0", "0", 1, 2.0}}, "tab separated") &&
           check_fam("F1 I1 0 0 1 2\r\n", {{"F1", "I1", "0", "0", 1, 2.0}}, "CRLF") &&
           check_fam("\nF1 I1 0 0 1 2\n\nF2 I2 0 0 2 3\n",
                     {{"F1", "I1", "0", "0", 1, 2.0}, {"F2", "I2", "0", "0", 2, 3.0}},
                     "blank lines") &&
           check_fam("F1 I1 0 0 1 2 F2 I2 0 0 2 3\n",
                     {{"F1", "I1", "0", "0", 1, 2.0}, {"F2", "I2", "0", "0", 2, 3.0}},
                     "two rows on one line");
}

bool test_atoi_semantics() {
    return check_fam("F1 I1 0 0 1 2.9\n", {{"F1", "I1", "0", "0", 1, 2.0}},
                     "decimal phenotype truncated") &&
           check_fam("F1 I1 0 0 1 NA\n", {{"F1", "I1", "0", "0", 1, 0.0}},
                     "non-numeric phenotype") &&
           check_fam("F1 I1 0 0 -9 -9\n", {{"F1", "I1", "0", "0", -9, -9.0}},
                     "missing sentinel");
}

bool test_short_rows() {
    return check_fam("F1 I1 0\n", {{"F1", "I1", "0", "0", 0, 0.0}}, "three tokens") &&
           check_fam("F1 I1 0 \n", {{"F1", "I1", "0", "0", 0, 0.0}}, "three tokens trailing space") &&
           check_fam("F1 I1 0 0 1\n", {{"F1", "I1", "0", "0", 1, 1.0}}, "five tokens") &&
           check_fam("F1 I1 0 0 1 \n", {{"F1", "I1", "0", "0", 1, 1.0}},
                     "five tokens trailing space");
}

bool test_extra_tokens() {
    return check_fam("F1 I1 0 0 1 2 extra\n",
                     {{"F1", "I1", "0", "0", 1, 2.0}, {"extra", "extra", "extra", "extra", 0, 0.0}},
                     "trailing token starts another row");
}

bool test_empty() {
    return check_fam("", {}, "empty input") &&
           check_fam("   \n", {}, "whitespace-only input");
}

} // namespace

int main() {
    bool ok = true;
    ok = test_rows() && ok;
    ok = test_atoi_semantics() && ok;
    ok = test_short_rows() && ok;
    ok = test_extra_tokens() && ok;
    ok = test_empty() && ok;
    if (!ok) return 1;
    std::cout << "fam_file tests passed" << std::endl;
    return 0;
}
