#include "data/individual/formats/IdList.h"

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

bool check_ids(const std::string& contents,
               const std::vector<std::string>& expected,
               const std::string& label) {
    std::istringstream input(contents);
    return check(id_list::read_individual_list(input) == expected, label + " differ");
}

bool test_pairs() {
    return check_ids("F1 I1\nF2 I2\n", {"F1:I1", "F2:I2"}, "pairs") &&
           check_ids("F1 I1", {"F1:I1"}, "unterminated last pair") &&
           check_ids("F1 I1 ", {"F1:I1"}, "trailing space") &&
           check_ids("F1\tI1\n", {"F1:I1"}, "tab separator") &&
           check_ids("F1    I1\n", {"F1:I1"}, "multiple spaces") &&
           check_ids("\nF1 I1\n", {"F1:I1"}, "leading blank line") &&
           check_ids("F1 I1\n\nF2 I2\n", {"F1:I1", "F2:I2"}, "blank line between pairs") &&
           check_ids("F1 I1\r\nF2 I2\r\n", {"F1:I1", "F2:I2"}, "CRLF line endings");
}

bool test_one_pair_per_line() {
    return check_ids("F1 I1 F2 I2\n", {"F1:I1"}, "two pairs on one line") &&
           check_ids("F1 I1 extra\n", {"F1:I1"}, "extra columns");
}

bool test_lone_token() {
    return check_ids("F1 I1\nF2", {"F1:I1"}, "lone token at EOF") &&
           check_ids("F1 I1\nF2 ", {"F1:I1", "F2:F2"}, "lone token before trailing space") &&
           check_ids("F1 I1\nF2\n", {"F1:I1", "F2:F2"}, "lone token before newline");
}

bool test_empty() {
    return check_ids("", {}, "empty input") &&
           check_ids("   \n\t\n", {}, "whitespace-only input");
}

bool test_duplicates() {
    return check_ids("F1 I1\nF1 I1\n", {"F1:I1", "F1:I1"}, "duplicate pairs");
}

bool check_prefixes(const std::string& contents,
                    const std::vector<std::string>& expected,
                    const std::string& label) {
    std::istringstream input(contents);
    return check(id_list::read_file_prefixes(input) == expected, label + " differ");
}

bool test_prefixes() {
    return check_prefixes("part0\npart1\n", {"part0", "part1"}, "file prefixes") &&
           check_prefixes("part0\n\npart1\n", {"part0", "part1"}, "blank lines skipped") &&
           check_prefixes("", {}, "empty input") &&
           check_prefixes("part0", {"part0"}, "unterminated line") &&
           check_prefixes("  \n", {"  "}, "whitespace-only line kept");
}

} // namespace

int main() {
    bool ok = true;
    ok = test_pairs() && ok;
    ok = test_one_pair_per_line() && ok;
    ok = test_lone_token() && ok;
    ok = test_empty() && ok;
    ok = test_duplicates() && ok;
    ok = test_prefixes() && ok;
    if (!ok) return 1;
    std::cout << "id_list tests passed" << std::endl;
    return 0;
}
