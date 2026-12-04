#include "data/individual/formats/BedFile.h"

#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

using Bits = std::vector<bool>;
using Plane = std::vector<Bits>;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool check_planes(const bed_file::Planes& planes,
                  const Plane& first, const Plane& second,
                  const std::string& label) {
    return check(planes.first_ == first, label + ": first plane differs") &&
           check(planes.second_ == second, label + ": second plane differs");
}

bool test_decode() {
    const std::string bytes("\x1b", 1);
    std::istringstream input(bytes);
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 1, 4, {1}, {1, 1, 1, 1}, 1, 4, planes);
    return check(ok, "single SNP read failed") &&
           check_planes(planes, {{false, false, true, true}}, {{false, true, false, true}},
                        "single SNP");
}

bool test_skipped_snp() {
    const std::string bytes("\xaa\x1b", 2);
    std::istringstream input(bytes);
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 2, 4, {0, 1}, {1, 1, 1, 1}, 1, 4, planes);
    return check(ok, "skipped SNP read failed") &&
           check_planes(planes, {{false, false, true, true}}, {{false, true, false, true}},
                        "skipped SNP");
}

bool test_skipped_individuals() {
    const std::string bytes("\xe4", 1);
    std::istringstream input(bytes);
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 1, 4, {1}, {1, 0, 1, 0}, 1, 2, planes);
    return check(ok, "individual subset read failed") &&
           check_planes(planes, {{true, false}}, {{true, true}}, "individual subset");
}

bool test_second_byte() {
    const std::string bytes("\x1b\x03", 2);
    std::istringstream input(bytes);
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 1, 5, {1}, {1, 1, 1, 1, 1}, 1, 5, planes);
    return check(ok, "five individuals read failed") &&
           check_planes(planes, {{false, false, true, true, false}},
                        {{false, true, false, true, false}}, "five individuals");
}

bool test_skipped_trailing_snp() {
    const std::string bytes("\x1b\xff", 2);
    std::istringstream input(bytes);
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 2, 4, {1, 0}, {1, 1, 1, 1}, 1, 4, planes);
    return check(ok, "trailing skipped SNP read failed") &&
           check_planes(planes, {{false, false, true, true}}, {{false, true, false, true}},
                        "trailing skipped SNP");
}

bool test_truncated_input() {
    std::istringstream input;
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 1, 4, {1}, {1, 1, 1, 1}, 1, 4, planes);
    return check(!ok, "truncated BED was accepted");
}

bool test_skipped_snp_does_not_fail_on_truncation() {
    std::istringstream input;
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 1, 4, {0}, {1, 1, 1, 1}, 0, 4, planes);
    return check(ok, "skipped SNP truncation reported an error") &&
           check_planes(planes, {}, {}, "skipped SNP truncation");
}

bool test_indexed_pairs() {
    const std::string bytes("\x1b\xaa\xe4", 3);
    std::istringstream input(bytes);
    Plane first(2, Bits(4)), second(2, Bits(4));
    bool ok = bed_file::read_snp_major_indexed(input, {{0, 0}, {2, 1}}, {1, 1, 1, 1}, first, second);
    return check(ok, "indexed read failed") &&
           check(first[0] == Bits({false, false, true, true}) &&
                     second[0] == Bits({false, true, false, true}),
                 "indexed first SNP differs") &&
           check(first[1] == Bits({true, true, false, false}) &&
                     second[1] == Bits({true, false, true, false}),
                 "indexed second SNP differs");
}

bool test_indexed_individual_subset() {
    const std::string bytes("\x1b\xe4", 2);
    std::istringstream input(bytes);
    Plane first(2, Bits(2)), second(2, Bits(2));
    bool ok = bed_file::read_snp_major_indexed(input, {{0, 0}, {1, 1}}, {1, 0, 1, 0}, first, second);
    return check(ok, "indexed subset read failed") &&
           check(first[0] == Bits({false, true}) && second[0] == Bits({false, false}),
                 "indexed subset first SNP differs") &&
           check(first[1] == Bits({true, false}) && second[1] == Bits({true, true}),
                 "indexed subset second SNP differs");
}

bool test_indexed_empty_pairs() {
    std::istringstream input;
    Plane first, second;
    bool ok = bed_file::read_snp_major_indexed(input, {}, {1, 1, 1, 1}, first, second);
    return check(ok && first.empty() && second.empty(), "empty pair list was not a no-op");
}

bool test_indexed_truncated() {
    std::istringstream input;
    Plane first(1, Bits(4)), second(1, Bits(4));
    bool ok = bed_file::read_snp_major_indexed(input, {{0, 0}}, {1, 1, 1, 1}, first, second);
    return check(!ok, "truncated indexed BED was accepted");
}

} // namespace

int main() {
    bool ok = true;
    ok = test_decode() && ok;
    ok = test_skipped_snp() && ok;
    ok = test_skipped_individuals() && ok;
    ok = test_second_byte() && ok;
    ok = test_skipped_trailing_snp() && ok;
    ok = test_truncated_input() && ok;
    ok = test_skipped_snp_does_not_fail_on_truncation() && ok;
    ok = test_indexed_pairs() && ok;
    ok = test_indexed_individual_subset() && ok;
    ok = test_indexed_empty_pairs() && ok;
    ok = test_indexed_truncated() && ok;
    if (!ok) return 1;
    std::cout << "bed_file tests passed" << std::endl;
    return 0;
}
