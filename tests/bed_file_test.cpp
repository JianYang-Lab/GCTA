#include "data/individual/BitRow.hpp"
#include "data/individual/formats/BedFile.h"

#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

BitRow make_row(std::initializer_list<bool> bits) {
    BitRow row(bits.size());
    std::size_t i = 0;
    for (bool bit : bits) row[i++] = bit;
    return row;
}

bool row_equals(const BitRow& row, std::initializer_list<bool> expected,
                const std::string& label) {
    if (!check(row.size() == expected.size(), label + " size differs")) return false;
    std::size_t i = 0;
    for (bool bit : expected) {
        if (!check(row[i] == bit, label + " bit " + std::to_string(i) + " differs")) return false;
        i++;
    }
    return true;
}

bool test_decode() {
    const std::string bytes("\x1b", 1);
    std::istringstream input(bytes);
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 1, 4, {1}, {1, 1, 1, 1}, 1, 4, planes);
    return check(ok, "single SNP read failed") &&
           check(planes.first_.size() == 1 && planes.second_.size() == 1,
                 "single SNP plane count differs") &&
           row_equals(planes.first_[0], {false, false, true, true}, "single SNP first") &&
           row_equals(planes.second_[0], {false, true, false, true}, "single SNP second");
}

bool test_skipped_snp() {
    const std::string bytes("\xaa\x1b", 2);
    std::istringstream input(bytes);
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 2, 4, {0, 1}, {1, 1, 1, 1}, 1, 4, planes);
    return check(ok, "skipped SNP read failed") &&
           check(planes.first_.size() == 1 && planes.second_.size() == 1,
                 "skipped SNP plane count differs") &&
           row_equals(planes.first_[0], {false, false, true, true}, "skipped SNP first") &&
           row_equals(planes.second_[0], {false, true, false, true}, "skipped SNP second");
}

bool test_skipped_individuals() {
    const std::string bytes("\xe4", 1);
    std::istringstream input(bytes);
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 1, 4, {1}, {1, 0, 1, 0}, 1, 2, planes);
    return check(ok, "individual subset read failed") &&
           check(planes.first_.size() == 1 && planes.second_.size() == 1,
                 "individual subset plane count differs") &&
           row_equals(planes.first_[0], {true, false}, "individual subset first") &&
           row_equals(planes.second_[0], {true, true}, "individual subset second");
}

bool test_second_byte() {
    const std::string bytes("\x1b\x03", 2);
    std::istringstream input(bytes);
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 1, 5, {1}, {1, 1, 1, 1, 1}, 1, 5, planes);
    return check(ok, "five individuals read failed") &&
           check(planes.first_.size() == 1 && planes.second_.size() == 1,
                 "five individuals plane count differs") &&
           row_equals(planes.first_[0], {false, false, true, true, false},
                      "five individuals first") &&
           row_equals(planes.second_[0], {false, true, false, true, false},
                      "five individuals second");
}

bool test_skipped_trailing_snp() {
    const std::string bytes("\x1b\xff", 2);
    std::istringstream input(bytes);
    bed_file::Planes planes;
    bool ok = bed_file::read_snp_major(input, 2, 4, {1, 0}, {1, 1, 1, 1}, 1, 4, planes);
    return check(ok, "trailing skipped SNP read failed") &&
           check(planes.first_.size() == 1 && planes.second_.size() == 1,
                 "trailing skipped SNP plane count differs") &&
           row_equals(planes.first_[0], {false, false, true, true},
                      "trailing skipped SNP first") &&
           row_equals(planes.second_[0], {false, true, false, true},
                      "trailing skipped SNP second");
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
           check(planes.first_.empty() && planes.second_.empty(),
                 "skipped SNP truncation produced planes");
}

bool test_indexed_pairs() {
    const std::string bytes("\x1b\xaa\xe4", 3);
    std::istringstream input(bytes);
    BitRows first{make_row({false, false, false, false}),
                  make_row({false, false, false, false})};
    BitRows second{make_row({false, false, false, false}),
                   make_row({false, false, false, false})};
    bool ok = bed_file::read_snp_major_indexed(input, {{0, 0}, {2, 1}}, {1, 1, 1, 1}, first, second);
    return check(ok, "indexed read failed") &&
           row_equals(first[0], {false, false, true, true}, "indexed first SNP first") &&
           row_equals(second[0], {false, true, false, true}, "indexed first SNP second") &&
           row_equals(first[1], {true, true, false, false}, "indexed second SNP first") &&
           row_equals(second[1], {true, false, true, false}, "indexed second SNP second");
}

bool test_indexed_individual_subset() {
    const std::string bytes("\x1b\xe4", 2);
    std::istringstream input(bytes);
    BitRows first{make_row({false, false}), make_row({false, false})};
    BitRows second{make_row({false, false}), make_row({false, false})};
    bool ok = bed_file::read_snp_major_indexed(input, {{0, 0}, {1, 1}}, {1, 0, 1, 0}, first, second);
    return check(ok, "indexed subset read failed") &&
           row_equals(first[0], {false, true}, "indexed subset first SNP first") &&
           row_equals(second[0], {false, false}, "indexed subset first SNP second") &&
           row_equals(first[1], {true, false}, "indexed subset second SNP first") &&
           row_equals(second[1], {true, true}, "indexed subset second SNP second");
}

bool test_indexed_empty_pairs() {
    std::istringstream input;
    BitRows first;
    BitRows second;
    bool ok = bed_file::read_snp_major_indexed(input, {}, {1, 1, 1, 1}, first, second);
    return check(ok && first.empty() && second.empty(), "empty pair list was not a no-op");
}

bool test_indexed_truncated() {
    std::istringstream input;
    BitRows first{make_row({false, false, false, false})};
    BitRows second{make_row({false, false, false, false})};
    bool ok = bed_file::read_snp_major_indexed(input, {{0, 0}}, {1, 1, 1, 1}, first, second);
    return check(!ok, "truncated indexed BED was accepted");
}

// The two alleles of one sample's code, read bit by bit from its byte.
std::pair<bool, bool> code_planes(std::uint8_t byte, int sample) {
    const int low = (byte >> (2 * (sample % 4))) & 1;
    const int high = (byte >> (2 * (sample % 4) + 1)) & 1;
    return {high == 0, low == 0};
}

bool planes_match_codes(const BitRow& first, const BitRow& second, const std::uint8_t* row,
                        int individual_count, const std::string& label) {
    for (int sample = 0; sample < individual_count; sample++) {
        const std::pair<bool, bool> expected = code_planes(row[sample / 4], sample);
        if (!check(first[sample] == expected.first && second[sample] == expected.second,
                   label + ": code of sample " + std::to_string(sample) + " differs")) {
            return false;
        }
    }
    for (std::size_t word_index = 0; word_index < first.word_count(); word_index++) {
        const std::size_t bits_left = individual_count - word_index * 64;
        const std::uint64_t used =
            bits_left >= 64 ? ~std::uint64_t{0} : (std::uint64_t{1} << bits_left) - 1;
        if (!check((first.data()[word_index] & ~used) == 0 && (second.data()[word_index] & ~used) == 0,
                   label + ": a bit past the last sample is set")) {
            return false;
        }
    }
    return true;
}

// The whole-row path must agree with a bit-at-a-time reading of the codes for
// every sample count, including a partly used last byte whose unused codes are
// set. Random bytes stand in for the padding, so every sample count appears
// with each of the four codes in its last byte.
bool test_whole_rows_match_codes() {
    std::mt19937 generator(12345);
    const int snp_count = 3;
    for (const int individual_count : {1, 2, 3, 4, 5, 7, 8, 63, 64, 65, 100, 129, 257, 1000}) {
        const std::size_t row_bytes = (static_cast<std::size_t>(individual_count) + 3) / 4;
        std::string bytes;
        std::vector<std::uint8_t> raw;
        for (std::size_t index = 0; index < row_bytes * snp_count; index++) {
            const auto value = static_cast<std::uint8_t>(generator());
            bytes.push_back(static_cast<char>(value));
            raw.push_back(value);
        }
        const std::string label = std::to_string(individual_count) + " samples";
        std::istringstream input(bytes);
        bed_file::Planes planes;
        if (!check(bed_file::read_snp_major(input, snp_count, individual_count, {1, 1, 1},
                                            std::vector<int>(individual_count, 1), snp_count,
                                            individual_count, planes),
                   "whole-row read failed for " + label)) {
            return false;
        }
        for (int snp = 0; snp < snp_count; snp++) {
            if (!planes_match_codes(planes.first_[snp], planes.second_[snp], raw.data() + snp * row_bytes,
                                    individual_count, "whole row, " + label)) {
                return false;
            }
        }

        std::istringstream indexed_input(bytes);
        BitRows first(snp_count, BitRow(individual_count));
        BitRows second(snp_count, BitRow(individual_count));
        if (!check(bed_file::read_snp_major_indexed(indexed_input, {{0, 0}, {1, 1}, {2, 2}},
                                                    std::vector<int>(individual_count, 1), first, second),
                   "indexed whole-row read failed for " + label)) {
            return false;
        }
        for (int snp = 0; snp < snp_count; snp++) {
            if (!planes_match_codes(first[snp], second[snp], raw.data() + snp * row_bytes, individual_count,
                                    "indexed whole row, " + label)) {
                return false;
            }
        }
    }
    return true;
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
    ok = test_whole_rows_match_codes() && ok;
    if (!ok) return 1;
    std::cout << "bed_file tests passed" << std::endl;
    return 0;
}
