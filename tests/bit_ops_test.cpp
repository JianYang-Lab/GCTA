#include "infra/aligned_memory.h"
#include "infra/bit_ops.hpp"
#include "infra/geno_word_counts.h"
#include "infra/popcount.h"

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {

std::uint64_t reference_reverse(std::uint64_t value) {
    std::uint64_t result = 0;
    for (int i = 0; i < 64; i++) {
        if ((value >> i) & 1ULL) result |= 1ULL << (63 - i);
    }
    return result;
}

std::uint64_t reference_interleave(std::uint32_t value) {
    std::uint64_t result = 0;
    for (int i = 0; i < 32; i++) {
        if ((value >> i) & 1U) result |= 1ULL << (2 * i);
    }
    return result;
}

// Independent bit-at-a-time trailing-zero count; value must be nonzero, the
// same precondition count_trailing_zeros64 and __builtin_ctzll share.
std::uint32_t reference_ctz(std::uint64_t value) {
    std::uint32_t count = 0;
    while ((value & 1ULL) == 0) {
        value >>= 1;
        count++;
    }
    return count;
}

bool same_sex_counts(const infra::SexGenoCounts& left, const infra::SexGenoCounts& right) {
    return left.even_ct_ == right.even_ct_ && left.odd_ct_ == right.odd_ct_ &&
           left.both_ct_ == right.both_ct_ && left.even_ct_m_ == right.even_ct_m_ &&
           left.odd_ct_m_ == right.odd_ct_m_ && left.both_ct_m_ == right.both_ct_m_;
}

bool same_x_counts(const infra::XFreqCounts& left, const infra::XFreqCounts& right) {
    return left.even_ct_ == right.even_ct_ && left.odd_ct_ == right.odd_ct_ &&
           left.both_ct_ == right.both_ct_ && left.odd_ct_m_ == right.odd_ct_m_ &&
           left.both_ct_m_ == right.both_ct_m_ && left.male_het_ct_ == right.male_het_ct_;
}

bool same_autosome_counts(const infra::AutosomeFreqCounts& left, const infra::AutosomeFreqCounts& right) {
    return left.even_ct_ == right.even_ct_ && left.odd_ct_ == right.odd_ct_ &&
           left.both_ct_ == right.both_ct_;
}

// Scalar per-sample oracle for the three word-count kernels. Each uint64 word
// holds 32 two-bit codes, sample k at bits 2*k (low) and 2*k+1 (high); the mask
// bit of sample k is tested at bit 2*k, matching the expanded gender mask.
void reference_word_counts(const std::vector<std::uint64_t>& words,
                           const std::vector<std::uint64_t>& masks,
                           infra::SexGenoCounts& sex, infra::XFreqCounts& x_freq,
                           infra::AutosomeFreqCounts& autosome) {
    for (std::size_t word_index = 0; word_index < words.size(); word_index++) {
        const std::uint64_t word = words[word_index];
        const std::uint64_t mask = masks[word_index];
        for (int bit = 0; bit < 32; bit++) {
            const std::uint32_t low_bit = static_cast<std::uint32_t>((word >> (2 * bit)) & 1ULL);
            const std::uint32_t high_bit = static_cast<std::uint32_t>((word >> (2 * bit + 1)) & 1ULL);
            const std::uint32_t both_bit = low_bit & high_bit;
            const std::uint32_t mask_bit = static_cast<std::uint32_t>((mask >> (2 * bit)) & 1ULL);

            sex.odd_ct_ += low_bit;
            sex.even_ct_ += high_bit;
            sex.both_ct_ += both_bit;
            sex.odd_ct_m_ += low_bit & mask_bit;
            sex.even_ct_m_ += high_bit & mask_bit;
            sex.both_ct_m_ += both_bit & mask_bit;

            x_freq.odd_ct_ += low_bit;
            x_freq.even_ct_ += high_bit;
            x_freq.both_ct_ += both_bit;
            x_freq.odd_ct_m_ += low_bit & mask_bit;
            x_freq.both_ct_m_ += both_bit & mask_bit;
            x_freq.male_het_ct_ += high_bit & (1 - low_bit) & (1 - mask_bit);

            autosome.odd_ct_ += low_bit;
            autosome.even_ct_ += high_bit;
            autosome.both_ct_ += both_bit;
        }
    }
}

bool test_interleave_and_reverse() {
    for (const std::uint64_t sample :
         {0ULL, 1ULL, 0x8000000000000000ULL, 0x0123456789ABCDEFULL, 0xFFFFFFFFFFFFFFFFULL, 0xAAAAAAAAAAAAAAAAULL}) {
        if (infra::reverse_bits64(sample) != reference_reverse(sample)) {
            std::cerr << "reverse_bits64 mismatch for " << sample << std::endl;
            return false;
        }
        // The SWAR fallback is exposed as infra::detail so it is verified on
        // this host too, where the compiler may select the builtin.
        if (infra::detail::reverse_bits64_swar(sample) != reference_reverse(sample)) {
            std::cerr << "reverse_bits64 swar fallback mismatch for " << sample << std::endl;
            return false;
        }
    }
    for (int bit = 0; bit < 32; bit++) {
        const std::uint32_t single = static_cast<std::uint32_t>(1U << bit);
        if (infra::interleave_zeros32(single) != reference_interleave(single)) {
            std::cerr << "interleave_zeros32 single-bit mismatch at bit " << bit << std::endl;
            return false;
        }
    }
    for (const std::uint32_t sample :
         {0U, 1U, 0xFFFFFFFFU, 0x55555555U, 0xAAAAAAAAU, 0x80000000U, 0x0000FFFFU, 0xFFFF0000U}) {
        if (infra::interleave_zeros32(sample) != reference_interleave(sample)) {
            std::cerr << "interleave_zeros32 boundary mismatch" << std::endl;
            return false;
        }
        // The SWAR fallback is exposed as infra::detail so it is verified on
        // this host too, where the runtime dispatch would pick pdep.
        if (infra::detail::interleave_zeros32_swar(sample) != reference_interleave(sample)) {
            std::cerr << "swar fallback boundary mismatch" << std::endl;
            return false;
        }
    }
    for (std::uint64_t i = 0; i < 16384; i++) {
        const std::uint64_t word = i * 6364136223846793005ULL + 1442695040888963407ULL;
        if (infra::reverse_bits64(word) != reference_reverse(word)) return false;
        if (infra::detail::reverse_bits64_swar(word) != reference_reverse(word)) return false;
        const std::uint32_t low = static_cast<std::uint32_t>(word >> 16);
        if (infra::interleave_zeros32(low) != reference_interleave(low)) return false;
    }
    return true;
}

int reference_popcount64(std::uint64_t word) {
    int count = 0;
    for (int bit = 0; bit < 64; bit++) {
        if ((word >> bit) & 1ULL) count++;
    }
    return count;
}

bool test_popcount64() {
    for (const std::uint64_t sample :
         {0ULL, 1ULL, ~0ULL, 0xAAAAAAAAAAAAAAAAULL, 0x5555555555555555ULL, 0x8000000000000000ULL}) {
        if (infra::popcount64(sample) != reference_popcount64(sample)) return false;
    }
    std::uint64_t state = 0x94D049BB133111EBULL;
    for (int i = 0; i < 4096; i++) {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        if (infra::popcount64(state) != reference_popcount64(state)) return false;
    }
    return true;
}

bool test_count_trailing_zeros() {
    for (int bit = 0; bit < 64; bit++) {
        const std::uint64_t single = 1ULL << bit;
        if (infra::count_trailing_zeros64(single) != static_cast<std::uint32_t>(bit)) {
            std::cerr << "count_trailing_zeros64 single-bit mismatch at bit " << bit << std::endl;
            return false;
        }
    }
    std::uint64_t state = 0x243F6A8885A308D3ULL;
    for (std::uint64_t i = 0; i < 16384; i++) {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        const std::uint64_t word = state == 0 ? 1ULL : state;
        if (infra::count_trailing_zeros64(word) != reference_ctz(word)) {
            std::cerr << "count_trailing_zeros64 mismatch for " << word << std::endl;
            return false;
        }
    }
    return true;
}

bool test_geno_word_counts() {
    const std::size_t word_counts[] = {0, 1, 2, 7, 64, 65, 257};
    const std::uint64_t dummy = 0;
    for (const std::size_t word_count : word_counts) {
        std::vector<std::uint64_t> words(word_count);
        std::vector<std::uint64_t> random_masks(word_count);
        std::uint64_t state = 0x9E3779B97F4A7C15ULL ^ word_count;
        for (std::size_t i = 0; i < word_count; i++) {
            state = state * 6364136223846793005ULL + 1442695040888963407ULL;
            words[i] = state ^ (state >> 23);
            state = state * 6364136223846793005ULL + 1442695040888963407ULL;
            random_masks[i] = state ^ (state >> 17);
        }
        for (int mask_kind = 0; mask_kind < 3; mask_kind++) {
            std::vector<std::uint64_t> masks = random_masks;
            if (mask_kind == 1) std::fill(masks.begin(), masks.end(), ~std::uint64_t{0});
            if (mask_kind == 2) std::fill(masks.begin(), masks.end(), std::uint64_t{0});
            infra::SexGenoCounts expected_sex;
            infra::XFreqCounts expected_x;
            infra::AutosomeFreqCounts expected_autosome;
            reference_word_counts(words, masks, expected_sex, expected_x, expected_autosome);

            const std::uint64_t* words_data = words.empty() ? &dummy : words.data();
            const std::uint64_t* masks_data = masks.empty() ? &dummy : masks.data();
            if (!same_sex_counts(infra::count_sex_geno_words(words_data, masks_data, word_count), expected_sex)) {
                std::cerr << "count_sex_geno_words mismatch for word_count " << word_count << std::endl;
                return false;
            }
            if (!same_x_counts(infra::count_x_freq_words(words_data, masks_data, word_count), expected_x)) {
                std::cerr << "count_x_freq_words mismatch for word_count " << word_count << std::endl;
                return false;
            }
            if (!same_autosome_counts(infra::count_autosome_freq_words(words_data, word_count),
                                      expected_autosome)) {
                std::cerr << "count_autosome_freq_words mismatch for word_count " << word_count << std::endl;
                return false;
            }
        }
    }
    return true;
}

} // namespace

int main() {
    if (!test_interleave_and_reverse() || !test_count_trailing_zeros() || !test_popcount64() ||
        !test_geno_word_counts()) {
        return 1;
    }

    const std::size_t line = infra::cache_line_size();
    if (line < 64 || (line & (line - 1)) != 0) {
        std::cerr << "invalid cache_line_size: " << line << std::endl;
        return 1;
    }
    std::cout << "bit_ops tests passed" << std::endl;
    return 0;
}
