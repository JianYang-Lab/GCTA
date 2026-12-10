#include "data/individual/BitRow.hpp"
#include "data/individual/GenotypeWordDecoder.hpp"

#include <cstddef>
#include <cstdint>
#include <iostream>
#include <string>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

// Stores one genotype code in the two planes: 0, 1 and 2 are the observed
// calls, any negative value is a missing call.
void set_code(BitRow& first, BitRow& second, std::size_t index, int code) {
    first[index] = code == 2 || code < 0;
    second[index] = code == 1 || code == 2;
}

std::uint8_t plane_code(bool first, bool second) {
    if (first && !second) return genotype_word::MISSING_CODE;
    return static_cast<std::uint8_t>((first ? 1 : 0) + (second ? 1 : 0));
}

bool check_word(const BitRow& first, const BitRow& second, std::size_t word_index,
                const std::string& label) {
    std::uint8_t codes[64];
    genotype_word::decode_word(first.data()[word_index], second.data()[word_index], codes);
    for (std::size_t lane = 0; lane < 64; lane++) {
        const std::size_t index = 64 * word_index + lane;
        const std::uint8_t expected =
            index < first.size() ? plane_code(first[index], second[index]) : std::uint8_t{0};
        if (!check(codes[lane] == expected,
                   label + " word " + std::to_string(word_index) + " lane " +
                       std::to_string(lane) + " differs")) return false;
    }
    return true;
}

bool test_missing_code_value() {
    return check(genotype_word::MISSING_CODE == 3, "missing code is not 3");
}

bool test_all_codes() {
    BitRow first(4), second(4);
    set_code(first, second, 0, 0);
    set_code(first, second, 1, 1);
    set_code(first, second, 2, 2);
    set_code(first, second, 3, -1);
    std::uint8_t codes[64];
    genotype_word::decode_word(first.data()[0], second.data()[0], codes);
    return check(codes[0] == 0 && codes[1] == 1 && codes[2] == 2 &&
                     codes[3] == genotype_word::MISSING_CODE,
                 "the four genotype codes are not decoded to 0, 1, 2 and missing") &&
           check(codes[4] == 0 && codes[63] == 0, "cleared bits are not decoded to 0");
}

bool test_layout_across_words() {
    const std::size_t sample_count = 130;
    BitRow first(sample_count);
    BitRow second(sample_count);
    for (std::size_t i = 0; i < sample_count; i++) {
        set_code(first, second, i, static_cast<int>(i % 4) - 1);
    }
    bool ok = check(first.size() == sample_count && first.word_count() == 3,
                    "fixture row shape differs");
    // Bit i must be stored in word i / 64 at position i % 64.
    ok = check((first.data()[1] & std::uint64_t{1}) != 0, "bit 64 is not the low bit of word 1") && ok;
    ok = check((first.data()[0] & (std::uint64_t{1} << 63)) != 0,
               "bit 63 is not the high bit of word 0") &&
         ok;
    ok = check((second.data()[1] & (std::uint64_t{1} << 2)) != 0,
               "bit 66 is not bit 2 of word 1") &&
         ok;
    ok = check((first.data()[2] & std::uint64_t{1}) != 0, "bit 128 is not the low bit of word 2") && ok;
    return ok && check_word(first, second, 0, "codes") &&
           check_word(first, second, 1, "codes") && check_word(first, second, 2, "codes");
}

bool test_boundary_bits() {
    // One code per word: 63 is the last bit of word 0, 64 and 65 straddle the
    // first boundary, 129 is in the used tail of word 2.
    BitRow first(130), second(130);
    set_code(first, second, 63, -1);
    set_code(first, second, 64, 1);
    set_code(first, second, 65, 2);
    set_code(first, second, 129, -1);
    std::uint8_t codes[64];
    genotype_word::decode_word(first.data()[0], second.data()[0], codes);
    bool ok = check(codes[63] == genotype_word::MISSING_CODE, "bit 63 is not missing") &&
              check(codes[62] == 0, "bit 62 is not clear");
    genotype_word::decode_word(first.data()[1], second.data()[1], codes);
    ok = check(codes[0] == 1, "bit 64 is not heterozygous") &&
         check(codes[1] == 2, "bit 65 is not homozygous") && check(codes[2] == 0, "bit 66 is not clear") && ok;
    genotype_word::decode_word(first.data()[2], second.data()[2], codes);
    return ok && check(codes[1] == genotype_word::MISSING_CODE, "bit 129 is not missing") &&
           check(codes[0] == 0 && codes[2] == 0, "bits around 129 are not clear");
}

bool test_keep_is_identity() {
    return check(genotype_word::keep_is_identity({}), "empty keep is not the identity") &&
           check(genotype_word::keep_is_identity({0, 1, 2}), "ordered keep is not the identity") &&
           check(!genotype_word::keep_is_identity({0, 2, 1}), "swapped keep is the identity") &&
           check(!genotype_word::keep_is_identity({1, 2}), "shifted keep is the identity");
}

} // namespace

int main() {
    bool ok = true;
    ok = test_missing_code_value() && ok;
    ok = test_all_codes() && ok;
    ok = test_layout_across_words() && ok;
    ok = test_boundary_bits() && ok;
    ok = test_keep_is_identity() && ok;
    if (!ok) return 1;
    std::cout << "genotype_word_decoder tests passed" << std::endl;
    return 0;
}
