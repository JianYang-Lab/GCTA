#include "data/individual/BitRow.hpp"
#include "data/individual/formats/BedFile.h"

#include "infra/bed_decode.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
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

// Bits past the last retained sample lie in the tail of the last word and must
// stay zero, because callers may read a whole word.
bool tail_bits_clear(const BitRow& row, std::size_t sample_count, const std::string& label) {
    for (std::size_t word_index = 0; word_index < row.word_count(); word_index++) {
        const std::size_t bits_left = sample_count - word_index * 64;
        const std::uint64_t used =
            bits_left >= 64 ? ~std::uint64_t{0} : (std::uint64_t{1} << bits_left) - 1;
        if (!check((row.data()[word_index] & ~used) == 0,
                   label + ": a bit past the last sample is set")) {
            return false;
        }
    }
    return true;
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
    return tail_bits_clear(first, static_cast<std::size_t>(individual_count), label) &&
           tail_bits_clear(second, static_cast<std::size_t>(individual_count), label);
}

// The retained sample indices of one individual mask, in ascending order.
std::vector<int> kept_indices(const std::vector<int>& individual_mask) {
    std::vector<int> kept;
    for (std::size_t i = 0; i < individual_mask.size(); i++) {
        if (individual_mask[i]) kept.push_back(static_cast<int>(i));
    }
    return kept;
}

// One sample-subset shape: first sample only, last sample only, every other
// sample, every seventh sample and all but one sample.
std::vector<int> subset_mask(int individual_count, int variant) {
    std::vector<int> mask(static_cast<std::size_t>(individual_count), 0);
    for (int i = 0; i < individual_count; i++) {
        bool keep = false;
        switch (variant) {
        case 0:
            keep = i == 0;
            break;
        case 1:
            keep = i == individual_count - 1;
            break;
        case 2:
            keep = i % 2 == 1;
            break;
        case 3:
            keep = i % 7 == 3;
            break;
        default:
            keep = i != individual_count / 2;
            break;
        }
        mask[static_cast<std::size_t>(i)] = keep ? 1 : 0;
    }
    return mask;
}

// Compares a subset plane against the kept codes of its packed row.
bool subset_planes_match_codes(const BitRow& first, const BitRow& second,
                               const std::uint8_t* row, const std::vector<int>& kept_samples,
                               const std::string& label) {
    if (!check(first.size() == kept_samples.size() && second.size() == kept_samples.size(),
               label + ": plane size differs")) {
        return false;
    }
    for (std::size_t k = 0; k < kept_samples.size(); k++) {
        const int sample = kept_samples[k];
        const std::pair<bool, bool> expected = code_planes(row[sample / 4], sample);
        if (!check(first[k] == expected.first && second[k] == expected.second,
                   label + ": code of sample " + std::to_string(sample) + " differs")) {
            return false;
        }
    }
    return tail_bits_clear(first, kept_samples.size(), label) &&
           tail_bits_clear(second, kept_samples.size(), label);
}

// The whole-row path must agree with a bit-at-a-time reading of the codes for
// every sample count, including a partly used last byte whose unused codes are
// set. Random bytes stand in for the padding, so every sample count appears
// with each of the four codes in its last byte.
bool test_whole_rows_match_codes() {
    std::mt19937 generator(12345);
    const int snp_count = 3;
    for (const int individual_count :
         {1, 2, 3, 4, 5, 7, 8, 15, 16, 17, 31, 32, 33, 61, 62, 63, 64, 65, 66, 100, 127, 128, 129, 191, 255, 256, 257, 511, 513, 1000}) {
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

// The whole-row reader maps retained rows across chunk starts. The payload
// holds more rows than one chunk, with retained rows before, on both sides of
// chunk boundaries and at the end.
bool test_whole_rows_across_chunks() {
    constexpr int snp_count = 20000;
    constexpr int individual_count = 4;
    std::mt19937 generator(54321);
    std::vector<std::uint8_t> raw(snp_count);
    for (std::uint8_t& value : raw) value = static_cast<std::uint8_t>(generator());
    const std::string bytes(reinterpret_cast<const char*>(raw.data()), raw.size());

    std::vector<int> snp_mask(snp_count, 0);
    const std::vector<int> retained = {0, 1, 8191, 8192, 8193, 16383, 16384, 19999};
    for (int index : retained) snp_mask[index] = 1;

    std::istringstream input(bytes);
    bed_file::Planes planes;
    if (!check(bed_file::read_snp_major(input, snp_count, individual_count, snp_mask,
                                        std::vector<int>(individual_count, 1),
                                        static_cast<int>(retained.size()), individual_count, planes),
               "chunked whole-row read failed")) {
        return false;
    }
    for (std::size_t k = 0; k < retained.size(); k++) {
        const int snp = retained[k];
        if (!planes_match_codes(planes.first_[k], planes.second_[k], raw.data() + snp, individual_count,
                                "chunked whole row " + std::to_string(snp))) {
            return false;
        }
    }
    return true;
}

// A short chunk that ends in skipped rows is accepted, because only retained
// rows check their read.
bool test_chunked_trailing_skipped_truncation() {
    constexpr int snp_count = 20000;
    constexpr int individual_count = 4;
    constexpr std::size_t available_rows = 8194;
    std::mt19937 generator(24680);
    std::vector<std::uint8_t> raw(available_rows);
    for (std::uint8_t& value : raw) value = static_cast<std::uint8_t>(generator());

    std::vector<int> snp_mask(snp_count, 0);
    const std::vector<int> retained = {0, 8192, 8193};
    for (int index : retained) snp_mask[index] = 1;

    std::istringstream input(std::string(reinterpret_cast<const char*>(raw.data()), raw.size()));
    bed_file::Planes planes;
    if (!check(bed_file::read_snp_major(input, snp_count, individual_count, snp_mask,
                                        std::vector<int>(individual_count, 1),
                                        static_cast<int>(retained.size()), individual_count, planes),
               "truncated trailing skipped rows reported an error")) {
        return false;
    }
    for (std::size_t k = 0; k < retained.size(); k++) {
        const int snp = retained[k];
        if (!planes_match_codes(planes.first_[k], planes.second_[k], raw.data() + snp, individual_count,
                                "truncated chunk row " + std::to_string(snp))) {
            return false;
        }
    }
    return true;
}

// A short chunk before a later retained row fails, even when the truncated
// row itself is skipped.
bool test_chunked_truncation_before_retained() {
    constexpr int snp_count = 20000;
    constexpr int individual_count = 4;
    std::mt19937 generator(13579);
    std::vector<std::uint8_t> raw(8194);
    for (std::uint8_t& value : raw) value = static_cast<std::uint8_t>(generator());

    std::vector<int> snp_mask(snp_count, 0);
    snp_mask[0] = 1;
    snp_mask[19999] = 1;

    std::istringstream input(std::string(reinterpret_cast<const char*>(raw.data()), raw.size()));
    bed_file::Planes planes;
    return check(!bed_file::read_snp_major(input, snp_count, individual_count, snp_mask,
                                           std::vector<int>(individual_count, 1), 2, individual_count,
                                           planes),
                 "truncation before a retained row was accepted");
}

// The indexed whole-row reader maps pairs across chunk starts.
bool test_indexed_across_chunks() {
    constexpr int snp_count = 20000;
    constexpr int individual_count = 4;
    std::mt19937 generator(97531);
    std::vector<std::uint8_t> raw(snp_count);
    for (std::uint8_t& value : raw) value = static_cast<std::uint8_t>(generator());
    const std::string bytes(reinterpret_cast<const char*>(raw.data()), raw.size());

    const std::vector<std::pair<int, int>> pairs = {
        {0, 0}, {8191, 1}, {8192, 2}, {8193, 3}, {16384, 4}, {19999, 5}};
    std::istringstream input(bytes);
    BitRows first(pairs.size(), BitRow(individual_count));
    BitRows second(pairs.size(), BitRow(individual_count));
    if (!check(bed_file::read_snp_major_indexed(input, pairs, std::vector<int>(individual_count, 1),
                                                first, second),
               "chunked indexed whole-row read failed")) {
        return false;
    }
    for (const auto& pair : pairs) {
        if (!planes_match_codes(first[pair.second], second[pair.second], raw.data() + pair.first,
                                individual_count,
                                "chunked indexed row " + std::to_string(pair.first))) {
            return false;
        }
    }
    return true;
}

// The indexed reader stops after its last pair, so it must not require the
// following rows, and a short chunk before a pair is an error.
bool test_indexed_chunk_truncation() {
    constexpr int individual_count = 4;
    std::mt19937 generator(86420);
    std::vector<std::uint8_t> raw(5000);
    for (std::uint8_t& value : raw) value = static_cast<std::uint8_t>(generator());

    std::istringstream truncated_input(std::string(reinterpret_cast<const char*>(raw.data()), raw.size()));
    BitRows truncated_first(2, BitRow(individual_count));
    BitRows truncated_second(2, BitRow(individual_count));
    if (!check(!bed_file::read_snp_major_indexed(truncated_input, {{0, 0}, {10000, 1}},
                                                 std::vector<int>(individual_count, 1), truncated_first,
                                                 truncated_second),
               "truncation before an indexed pair was accepted")) {
        return false;
    }

    std::vector<std::uint8_t> short_raw(8193);
    for (std::uint8_t& value : short_raw) value = static_cast<std::uint8_t>(generator());
    std::istringstream short_input(std::string(reinterpret_cast<const char*>(short_raw.data()),
                                               short_raw.size()));
    BitRows short_first(2, BitRow(individual_count));
    BitRows short_second(2, BitRow(individual_count));
    return check(bed_file::read_snp_major_indexed(short_input, {{0, 0}, {8192, 1}},
                                                  std::vector<int>(individual_count, 1), short_first,
                                                  short_second),
                 "indexed read consumed rows after its last pair");
}

// The subset path gathers only the kept samples of each row. Random bytes make
// every sample count and mask see all four codes, and the checks cover words
// that mix kept and skipped samples as well as the zeroed tail of the last
// word.
bool test_subset_rows_match_codes() {
    std::mt19937 generator(20240607);
    const int snp_count = 4;
    const std::vector<int> counts = {1, 2, 3, 4, 5, 7, 8, 16, 63, 64,
                                     65, 100, 127, 128, 129, 191, 192, 193, 500, 1000};
    for (const int individual_count : counts) {
        const std::size_t row_bytes = (static_cast<std::size_t>(individual_count) + 3) / 4;
        std::string bytes;
        std::vector<std::uint8_t> raw;
        for (std::size_t index = 0; index < row_bytes * snp_count; index++) {
            const auto value = static_cast<std::uint8_t>(generator());
            bytes.push_back(static_cast<char>(value));
            raw.push_back(value);
        }
        for (int variant = 0; variant < 5; variant++) {
            const std::vector<int> mask = subset_mask(individual_count, variant);
            const std::vector<int> kept = kept_indices(mask);
            const std::string label =
                std::to_string(individual_count) + " samples, mask " + std::to_string(variant);
            std::istringstream input(bytes);
            bed_file::Planes planes;
            if (!check(bed_file::read_snp_major(input, snp_count, individual_count,
                                                std::vector<int>(snp_count, 1), mask, snp_count,
                                                static_cast<int>(kept.size()), planes),
                       "subset read failed for " + label)) {
                return false;
            }
            for (int snp = 0; snp < snp_count; snp++) {
                if (!subset_planes_match_codes(
                        planes.first_[snp], planes.second_[snp],
                        raw.data() + static_cast<std::size_t>(snp) * row_bytes, kept,
                        "subset row, " + label)) {
                    return false;
                }
            }

            std::istringstream indexed_input(bytes);
            BitRows first(snp_count, BitRow(kept.size()));
            BitRows second(snp_count, BitRow(kept.size()));
            std::vector<std::pair<int, int>> pairs;
            for (int snp = 0; snp < snp_count; snp++) pairs.emplace_back(snp, snp);
            if (!check(bed_file::read_snp_major_indexed(indexed_input, pairs, mask, first, second),
                       "indexed subset read failed for " + label)) {
                return false;
            }
            for (int snp = 0; snp < snp_count; snp++) {
                if (!subset_planes_match_codes(
                        first[snp], second[snp],
                        raw.data() + static_cast<std::size_t>(snp) * row_bytes, kept,
                        "indexed subset row, " + label)) {
                    return false;
                }
            }
        }
    }
    return true;
}

// The subset reader maps retained rows across chunk starts and seeks over long
// runs of skipped rows instead of streaming them.
bool test_subset_rows_across_chunks() {
    constexpr int snp_count = 20000;
    constexpr int individual_count = 8;
    constexpr int row_bytes = 2;
    constexpr int available_rows = snp_count;
    std::mt19937 generator(314159);
    std::vector<std::uint8_t> raw(static_cast<std::size_t>(available_rows) * row_bytes);
    for (std::uint8_t& value : raw) value = static_cast<std::uint8_t>(generator());
    const std::string bytes(reinterpret_cast<const char*>(raw.data()), raw.size());
    const std::vector<int> mask = {1, 0, 1, 1, 0, 0, 1, 0};
    const std::vector<int> kept = kept_indices(mask);

    const auto check_snp_major = [&](const std::vector<int>& retained) {
        std::vector<int> snp_mask(snp_count, 0);
        for (int index : retained) snp_mask[index] = 1;
        std::istringstream input(bytes);
        bed_file::Planes planes;
        if (!check(bed_file::read_snp_major(input, snp_count, individual_count, snp_mask, mask,
                                            static_cast<int>(retained.size()),
                                            static_cast<int>(kept.size()), planes),
                   "subset chunk read failed")) {
            return false;
        }
        for (std::size_t k = 0; k < retained.size(); k++) {
            const int snp = retained[k];
            if (!subset_planes_match_codes(
                    planes.first_[k], planes.second_[k],
                    raw.data() + static_cast<std::size_t>(snp) * row_bytes, kept,
                    "subset chunk row " + std::to_string(snp))) {
                return false;
            }
        }
        return true;
    };
    const auto check_indexed = [&](const std::vector<std::pair<int, int>>& pairs) {
        std::istringstream input(bytes);
        BitRows first(pairs.size(), BitRow(kept.size()));
        BitRows second(pairs.size(), BitRow(kept.size()));
        if (!check(bed_file::read_snp_major_indexed(input, pairs, mask, first, second),
                   "indexed subset chunk read failed")) {
            return false;
        }
        for (std::size_t k = 0; k < pairs.size(); k++) {
            const int snp = pairs[k].first;
            if (!subset_planes_match_codes(
                    first[pairs[k].second], second[pairs[k].second],
                    raw.data() + static_cast<std::size_t>(snp) * row_bytes, kept,
                    "indexed subset chunk row " + std::to_string(snp))) {
                return false;
            }
        }
        return true;
    };

    // Retained rows before, on both sides of and after chunk boundaries.
    if (!check_snp_major({0, 1, 8191, 8192, 8193, 19999})) return false;
    // A gap at the start and a gap before the last retained row.
    if (!check_snp_major({9000, 19999})) return false;
    if (!check_indexed({{0, 0}, {1, 1}, {8191, 2}, {8192, 3}, {8193, 4}, {19999, 5}})) {
        return false;
    }
    return check_indexed({{9000, 0}, {19999, 1}});
}

// Truncation on the subset path follows the whole-row rules: a short read of
// a retained row fails, a short read of skipped trailing rows does not, and a
// skipped gap before a retained row still fails.
bool test_subset_truncation() {
    constexpr int snp_count = 20000;
    constexpr int individual_count = 5;
    constexpr int row_bytes = 2;
    constexpr int available_rows = 8194;
    std::mt19937 generator(271828);
    std::vector<std::uint8_t> raw(static_cast<std::size_t>(available_rows) * row_bytes);
    for (std::uint8_t& value : raw) value = static_cast<std::uint8_t>(generator());
    const std::string bytes(reinterpret_cast<const char*>(raw.data()), raw.size());
    const std::vector<int> mask = {1, 0, 1, 0, 1};
    const std::vector<int> kept = kept_indices(mask);

    // Rows 8194..19999 are missing, but only skipped rows follow the last
    // retained row.
    {
        const std::vector<int> retained = {0, 8192, 8193};
        std::vector<int> snp_mask(snp_count, 0);
        for (int index : retained) snp_mask[index] = 1;
        std::istringstream input(bytes);
        bed_file::Planes planes;
        if (!check(bed_file::read_snp_major(input, snp_count, individual_count, snp_mask, mask,
                                            static_cast<int>(retained.size()),
                                            static_cast<int>(kept.size()), planes),
                   "subset trailing skipped truncation reported an error")) {
            return false;
        }
        for (std::size_t k = 0; k < retained.size(); k++) {
            const int snp = retained[k];
            if (!subset_planes_match_codes(
                    planes.first_[k], planes.second_[k],
                    raw.data() + static_cast<std::size_t>(snp) * row_bytes, kept,
                    "subset trailing row " + std::to_string(snp))) {
                return false;
            }
        }
    }
    {
        const std::vector<std::pair<int, int>> pairs = {{0, 0}, {8192, 1}, {8193, 2}};
        std::istringstream input(bytes);
        BitRows first(pairs.size(), BitRow(kept.size()));
        BitRows second(pairs.size(), BitRow(kept.size()));
        if (!check(bed_file::read_snp_major_indexed(input, pairs, mask, first, second),
                   "indexed subset trailing skipped truncation reported an error")) {
            return false;
        }
        for (std::size_t k = 0; k < pairs.size(); k++) {
            const int snp = pairs[k].first;
            if (!subset_planes_match_codes(
                    first[pairs[k].second], second[pairs[k].second],
                    raw.data() + static_cast<std::size_t>(snp) * row_bytes, kept,
                    "indexed subset trailing row " + std::to_string(snp))) {
                return false;
            }
        }
    }

    // A retained row across a skipped gap was truncated away.
    {
        std::vector<int> snp_mask(snp_count, 0);
        snp_mask[0] = 1;
        snp_mask[19999] = 1;
        std::istringstream input(bytes);
        bed_file::Planes planes;
        if (!check(!bed_file::read_snp_major(input, snp_count, individual_count, snp_mask, mask, 2,
                                             static_cast<int>(kept.size()), planes),
                   "subset gap truncation was accepted")) {
            return false;
        }
    }
    {
        std::istringstream input(bytes);
        BitRows first(2, BitRow(kept.size()));
        BitRows second(2, BitRow(kept.size()));
        if (!check(!bed_file::read_snp_major_indexed(input, {{0, 0}, {19999, 1}}, mask, first,
                                                     second),
                   "indexed subset gap truncation was accepted")) {
            return false;
        }
    }

    // The first chunk itself is short, with no gap before the missing row.
    const std::string short_bytes(reinterpret_cast<const char*>(raw.data()), 100 * row_bytes);
    {
        std::vector<int> snp_mask(snp_count, 0);
        snp_mask[0] = 1;
        snp_mask[19999] = 1;
        std::istringstream input(short_bytes);
        bed_file::Planes planes;
        if (!check(!bed_file::read_snp_major(input, snp_count, individual_count, snp_mask, mask, 2,
                                             static_cast<int>(kept.size()), planes),
                   "subset short chunk truncation was accepted")) {
            return false;
        }
    }
    {
        std::istringstream input(short_bytes);
        BitRows first(2, BitRow(kept.size()));
        BitRows second(2, BitRow(kept.size()));
        return check(!bed_file::read_snp_major_indexed(input, {{0, 0}, {19999, 1}}, mask, first,
                                                       second),
                     "indexed subset short chunk truncation was accepted");
    }
}

// Zero samples pack no bytes per row; the readers must neither divide by zero
// nor seek.
bool test_zero_samples() {
    std::istringstream input;
    bed_file::Planes planes;
    if (!check(bed_file::read_snp_major(input, 2, 0, {1, 1}, {}, 2, 0, planes),
               "zero-sample read failed")) {
        return false;
    }
    if (!check(planes.first_.size() == 2 && planes.second_.size() == 2 &&
                   planes.first_[0].size() == 0 && planes.second_[1].size() == 0,
               "zero-sample planes differ")) {
        return false;
    }

    std::istringstream indexed_input;
    BitRows first(2, BitRow(0));
    BitRows second(2, BitRow(0));
    if (!check(bed_file::read_snp_major_indexed(indexed_input, {{0, 0}, {10000, 1}}, {}, first,
                                                second),
               "zero-sample indexed read failed")) {
        return false;
    }

    std::vector<int> snp_mask(10001, 0);
    snp_mask[0] = 1;
    snp_mask[10000] = 1;
    std::istringstream gap_input;
    bed_file::Planes gap_planes;
    return check(bed_file::read_snp_major(gap_input, 10001, 0, snp_mask, {}, 2, 0, gap_planes),
                 "zero-sample gap read failed");
}

// A nonempty sample axis that keeps nothing still consumes retained rows but
// writes no words.
bool test_empty_kept_samples() {
    const std::string bytes("\xff\x00", 2);
    const std::vector<int> mask = {0, 0, 0, 0};
    std::istringstream input(bytes);
    bed_file::Planes planes;
    if (!check(bed_file::read_snp_major(input, 2, 4, {1, 1}, mask, 2, 0, planes),
               "empty kept samples read failed")) {
        return false;
    }
    if (!check(planes.first_.size() == 2 && planes.first_[0].size() == 0 &&
                   planes.second_[1].size() == 0,
               "empty kept sample planes differ")) {
        return false;
    }

    std::istringstream indexed_input(bytes);
    BitRows first(2, BitRow(0));
    BitRows second(2, BitRow(0));
    if (!check(bed_file::read_snp_major_indexed(indexed_input, {{0, 0}, {1, 1}}, mask, first, second),
               "indexed empty kept samples read failed")) {
        return false;
    }

    // A retained row still needs its packed bytes even when nothing is kept.
    std::istringstream truncated_input(std::string(1, '\0'));
    bed_file::Planes truncated_planes;
    return check(!bed_file::read_snp_major(truncated_input, 2, 4, {1, 1}, mask, 2, 0,
                                           truncated_planes),
                 "empty kept samples accepted a truncated retained row");
}

bool little_endian_host() {
    const std::uint32_t one = 1;
    std::uint8_t first_byte = 0;
    std::memcpy(&first_byte, &one, sizeof(first_byte));
    return first_byte == 1;
}

// Calls infra::expand_bed_row directly with sentinel words after the output
// allocation and garbage in the tail-padding bytes. On NEON targets this
// exercises the vector kernel; on other targets the scalar SWAR kernel. Both
// must match a bit-at-a-time oracle regardless of tail garbage, leave bits past
// individual_count clear and never write past word_count words.
bool test_expand_bed_row_contract() {
    constexpr std::uint64_t SENTINEL = 0xDEADBEEFCAFEF00DULL;
    std::mt19937 generator(778899);
    const bool little_endian = little_endian_host();
    for (const int individual_count :
         {0, 1, 2, 3, 4, 5, 7, 15, 16, 17, 31, 32, 33, 63, 64, 65, 66, 127, 128, 129, 257}) {
        const std::size_t row_bytes = static_cast<std::size_t>((individual_count + 3) / 4);
        const int word_count = (individual_count + 63) / 64;
        std::vector<std::uint8_t> row(row_bytes, 0);
        for (std::uint8_t& byte : row) byte = static_cast<std::uint8_t>(generator());
        if (individual_count > 0 && individual_count % 4 != 0) {
            const int unused_shift = 2 * (individual_count % 4);
            row[row_bytes - 1] |= static_cast<std::uint8_t>(0xFFU << unused_shift);
        }

        std::vector<std::uint64_t> expected_first(static_cast<std::size_t>(word_count), 0);
        std::vector<std::uint64_t> expected_second(static_cast<std::size_t>(word_count), 0);
        for (int word_index = 0; word_index < word_count; word_index++) {
            const int samples_left = std::min(64, individual_count - word_index * 64);
            for (int offset = 0; offset < samples_left; offset++) {
                const int sample = word_index * 64 + offset;
                const std::pair<bool, bool> expected = code_planes(row[static_cast<std::size_t>(sample / 4)], sample);
                if (expected.first) expected_first[static_cast<std::size_t>(word_index)] |= 1ULL << offset;
                if (expected.second) expected_second[static_cast<std::size_t>(word_index)] |= 1ULL << offset;
            }
        }

        for (int tail_variant = 0; tail_variant < 3; tail_variant++) {
            std::vector<std::uint8_t> padded(row_bytes + infra::BED_ROW_TAIL_PADDING, 0);
            for (std::size_t i = 0; i < row_bytes; i++) padded[i] = row[i];
            for (std::size_t i = row_bytes; i < padded.size(); i++) {
                padded[i] = tail_variant == 0 ? 0x00U : (tail_variant == 1 ? 0xFFU : static_cast<std::uint8_t>(generator()));
            }

            std::vector<std::uint64_t> first_words(static_cast<std::size_t>(word_count) + 2, SENTINEL);
            std::vector<std::uint64_t> second_words(static_cast<std::size_t>(word_count) + 2, SENTINEL);
            infra::expand_bed_row(padded.data(), individual_count, little_endian, first_words.data(),
                                  second_words.data());

            const std::string label = "expand_bed_row " + std::to_string(individual_count) +
                                      " samples, tail " + std::to_string(tail_variant);
            if (!check(first_words[static_cast<std::size_t>(word_count)] == SENTINEL &&
                           second_words[static_cast<std::size_t>(word_count)] == SENTINEL &&
                           first_words[static_cast<std::size_t>(word_count) + 1] == SENTINEL &&
                           second_words[static_cast<std::size_t>(word_count) + 1] == SENTINEL,
                       label + ": wrote past word_count")) {
                return false;
            }
            for (int word_index = 0; word_index < word_count; word_index++) {
                const auto index = static_cast<std::size_t>(word_index);
                if (!check(first_words[index] == expected_first[index] &&
                               second_words[index] == expected_second[index],
                           label + ": word differs from oracle")) {
                    return false;
                }
            }
        }
    }
    return true;
}

// A short read one byte short of a full 8192-row chunk still expands the
// complete retained rows before the short read and leaves later rows untouched.
bool test_partial_chunk_complete_rows() {
    constexpr int snp_count = 9000;
    constexpr int individual_count = 73;
    constexpr int chunk_rows = 8192;
    const std::size_t row_bytes = static_cast<std::size_t>((individual_count + 3) / 4);
    std::mt19937 generator(99117);
    std::vector<std::uint8_t> raw(row_bytes * snp_count);
    for (std::uint8_t& value : raw) value = static_cast<std::uint8_t>(generator());

    const std::vector<int> retained = {0, 4096, 8190, 8191, 8192, 8999};
    std::vector<int> snp_mask(snp_count, 0);
    for (int snp : retained) snp_mask[snp] = 1;

    const std::size_t available_bytes = static_cast<std::size_t>(chunk_rows) * row_bytes - 1;
    std::istringstream input(std::string(reinterpret_cast<const char*>(raw.data()), available_bytes));
    bed_file::Planes planes;
    if (!check(!bed_file::read_snp_major(input, snp_count, individual_count, snp_mask,
                                         std::vector<int>(individual_count, 1),
                                         static_cast<int>(retained.size()), individual_count, planes),
               "partial row in chunk did not report a short read")) {
        return false;
    }

    for (std::size_t k = 0; k < 3; k++) {
        const int snp = retained[k];
        if (!planes_match_codes(planes.first_[k], planes.second_[k],
                                raw.data() + static_cast<std::size_t>(snp) * row_bytes,
                                individual_count, "complete row before partial chunk end")) {
            return false;
        }
    }
    for (std::size_t k = 3; k < retained.size(); k++) {
        for (std::size_t word_index = 0; word_index < planes.first_[k].word_count(); word_index++) {
            if (!check(planes.first_[k].data()[word_index] == 0 && planes.second_[k].data()[word_index] == 0,
                       "row past short chunk was modified")) {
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
    ok = test_whole_rows_across_chunks() && ok;
    ok = test_chunked_trailing_skipped_truncation() && ok;
    ok = test_chunked_truncation_before_retained() && ok;
    ok = test_indexed_across_chunks() && ok;
    ok = test_indexed_chunk_truncation() && ok;
    ok = test_subset_rows_match_codes() && ok;
    ok = test_subset_rows_across_chunks() && ok;
    ok = test_subset_truncation() && ok;
    ok = test_zero_samples() && ok;
    ok = test_empty_kept_samples() && ok;
    ok = test_expand_bed_row_contract() && ok;
    ok = test_partial_chunk_complete_rows() && ok;
    if (!ok) return 1;
    std::cout << "bed_file tests passed" << std::endl;
    return 0;
}
