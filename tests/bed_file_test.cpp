#include "individual/formats/BedFile.h"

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

bool checkPlanes(const BedFile::Planes& planes,
                 const Plane& first, const Plane& second,
                 const std::string& label) {
    return check(planes.first == first, label + ": first plane differs") &&
           check(planes.second == second, label + ": second plane differs");
}

bool testDecode() {
    const std::string bytes("\x1b", 1);
    std::istringstream input(bytes);
    BedFile::Planes planes;
    bool ok = BedFile::readSnpMajor(input, 1, 4, {1}, {1, 1, 1, 1}, 1, 4, planes);
    return check(ok, "single SNP read failed") &&
           checkPlanes(planes, {{false, false, true, true}}, {{false, true, false, true}},
                       "single SNP");
}

bool testSkippedSnp() {
    const std::string bytes("\xaa\x1b", 2);
    std::istringstream input(bytes);
    BedFile::Planes planes;
    bool ok = BedFile::readSnpMajor(input, 2, 4, {0, 1}, {1, 1, 1, 1}, 1, 4, planes);
    return check(ok, "skipped SNP read failed") &&
           checkPlanes(planes, {{false, false, true, true}}, {{false, true, false, true}},
                       "skipped SNP");
}

bool testSkippedIndividuals() {
    const std::string bytes("\xe4", 1);
    std::istringstream input(bytes);
    BedFile::Planes planes;
    bool ok = BedFile::readSnpMajor(input, 1, 4, {1}, {1, 0, 1, 0}, 1, 2, planes);
    return check(ok, "individual subset read failed") &&
           checkPlanes(planes, {{true, false}}, {{true, true}}, "individual subset");
}

bool testSecondByte() {
    const std::string bytes("\x1b\x03", 2);
    std::istringstream input(bytes);
    BedFile::Planes planes;
    bool ok = BedFile::readSnpMajor(input, 1, 5, {1}, {1, 1, 1, 1, 1}, 1, 5, planes);
    return check(ok, "five individuals read failed") &&
           checkPlanes(planes, {{false, false, true, true, false}},
                       {{false, true, false, true, false}}, "five individuals");
}

bool testSkippedTrailingSnp() {
    const std::string bytes("\x1b\xff", 2);
    std::istringstream input(bytes);
    BedFile::Planes planes;
    bool ok = BedFile::readSnpMajor(input, 2, 4, {1, 0}, {1, 1, 1, 1}, 1, 4, planes);
    return check(ok, "trailing skipped SNP read failed") &&
           checkPlanes(planes, {{false, false, true, true}}, {{false, true, false, true}},
                       "trailing skipped SNP");
}

bool testTruncatedInput() {
    std::istringstream input;
    BedFile::Planes planes;
    bool ok = BedFile::readSnpMajor(input, 1, 4, {1}, {1, 1, 1, 1}, 1, 4, planes);
    return check(!ok, "truncated BED was accepted");
}

bool testSkippedSnpDoesNotFailOnTruncation() {
    std::istringstream input;
    BedFile::Planes planes;
    bool ok = BedFile::readSnpMajor(input, 1, 4, {0}, {1, 1, 1, 1}, 0, 4, planes);
    return check(ok, "skipped SNP truncation reported an error") &&
           checkPlanes(planes, {}, {}, "skipped SNP truncation");
}

bool testIndexedPairs() {
    const std::string bytes("\x1b\xaa\xe4", 3);
    std::istringstream input(bytes);
    Plane first(2, Bits(4)), second(2, Bits(4));
    bool ok = BedFile::readSnpMajorIndexed(input, {{0, 0}, {2, 1}}, {1, 1, 1, 1}, first, second);
    return check(ok, "indexed read failed") &&
           check(first[0] == Bits({false, false, true, true}) &&
                     second[0] == Bits({false, true, false, true}),
                 "indexed first SNP differs") &&
           check(first[1] == Bits({true, true, false, false}) &&
                     second[1] == Bits({true, false, true, false}),
                 "indexed second SNP differs");
}

bool testIndexedIndividualSubset() {
    const std::string bytes("\x1b\xe4", 2);
    std::istringstream input(bytes);
    Plane first(2, Bits(2)), second(2, Bits(2));
    bool ok = BedFile::readSnpMajorIndexed(input, {{0, 0}, {1, 1}}, {1, 0, 1, 0}, first, second);
    return check(ok, "indexed subset read failed") &&
           check(first[0] == Bits({false, true}) && second[0] == Bits({false, false}),
                 "indexed subset first SNP differs") &&
           check(first[1] == Bits({true, false}) && second[1] == Bits({true, true}),
                 "indexed subset second SNP differs");
}

bool testIndexedEmptyPairs() {
    std::istringstream input;
    Plane first, second;
    bool ok = BedFile::readSnpMajorIndexed(input, {}, {1, 1, 1, 1}, first, second);
    return check(ok && first.empty() && second.empty(), "empty pair list was not a no-op");
}

bool testIndexedTruncated() {
    std::istringstream input;
    Plane first(1, Bits(4)), second(1, Bits(4));
    bool ok = BedFile::readSnpMajorIndexed(input, {{0, 0}}, {1, 1, 1, 1}, first, second);
    return check(!ok, "truncated indexed BED was accepted");
}

} // namespace

int main() {
    bool ok = true;
    ok = testDecode() && ok;
    ok = testSkippedSnp() && ok;
    ok = testSkippedIndividuals() && ok;
    ok = testSecondByte() && ok;
    ok = testSkippedTrailingSnp() && ok;
    ok = testTruncatedInput() && ok;
    ok = testSkippedSnpDoesNotFailOnTruncation() && ok;
    ok = testIndexedPairs() && ok;
    ok = testIndexedIndividualSubset() && ok;
    ok = testIndexedEmptyPairs() && ok;
    ok = testIndexedTruncated() && ok;
    if (!ok) return 1;
    std::cout << "bed_file tests passed" << std::endl;
    return 0;
}
