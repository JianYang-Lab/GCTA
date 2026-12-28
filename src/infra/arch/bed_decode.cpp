#include "infra/architecture.h"
#include "infra/bed_decode.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>

#if GCTA_SIMD_NEON && GCTA_CPU_LITTLE_ENDIAN
#include <arm_neon.h>
#endif

namespace infra {
namespace {

constexpr int SAMPLES_PER_WORD = 64;

#if GCTA_SIMD_NEON && GCTA_CPU_LITTLE_ENDIAN

// Expands a whole row 16 bytes (64 samples) at a time. Each byte holds four
// two-bit codes; the packing steps gather one plane's codes into a nibble per
// byte and the unzip joins neighbouring nibbles into one byte, so bit k of
// each packed word is sample k of that word. The row buffer is padded, so a
// load may reach past the row's packed bytes; valid_mask clears the samples
// the row does not have. The compile-time guard fixes the target's byte order.
void expand_row_neon(const std::uint8_t* row, int individual_count, std::uint64_t* first_words,
                     std::uint64_t* second_words) {
    constexpr int BYTES_PER_WORD = SAMPLES_PER_WORD / 4;
    const uint8x16_t even_bits = vdupq_n_u8(0x55);
    const uint8x16_t pair_bits = vdupq_n_u8(0x33);
    const uint8x16_t nibble_bits = vdupq_n_u8(0x0f);
    const int word_count = (individual_count + SAMPLES_PER_WORD - 1) / SAMPLES_PER_WORD;
    for (int word_index = 0; word_index < word_count; word_index++) {
        const uint8x16_t raw = vld1q_u8(row + static_cast<std::size_t>(word_index) * BYTES_PER_WORD);
        // even holds the codes' low bits (the second allele) and odd the high
        // bits (the first allele) before the packing below.
        uint8x16_t even = vandq_u8(raw, even_bits);
        uint8x16_t odd = vandq_u8(vshrq_n_u8(raw, 1), even_bits);
        even = vandq_u8(vorrq_u8(even, vsriq_n_u8(even, even, 1)), pair_bits);
        odd = vandq_u8(vorrq_u8(odd, vsriq_n_u8(odd, odd, 1)), pair_bits);
        even = vandq_u8(vorrq_u8(even, vsriq_n_u8(even, even, 2)), nibble_bits);
        odd = vandq_u8(vorrq_u8(odd, vsriq_n_u8(odd, odd, 2)), nibble_bits);
        const uint8x16_t packed_second = vsliq_n_u8(vuzp1q_u8(even, even), vuzp2q_u8(even, even), 4);
        const uint8x16_t packed_first = vsliq_n_u8(vuzp1q_u8(odd, odd), vuzp2q_u8(odd, odd), 4);
        const std::uint64_t first_bits = vget_lane_u64(vreinterpret_u64_u8(vget_low_u8(packed_first)), 0);
        const std::uint64_t second_bits = vget_lane_u64(vreinterpret_u64_u8(vget_low_u8(packed_second)), 0);
        const int samples_left =
            std::min(SAMPLES_PER_WORD, individual_count - word_index * SAMPLES_PER_WORD);
        // The mask keeps the code bits of the samples that exist, so the
        // unused codes of a row's last byte stay 0.
        const std::uint64_t valid_mask =
            samples_left >= SAMPLES_PER_WORD ? ~std::uint64_t(0) : ((std::uint64_t(1) << samples_left) - 1);
        // An allele is present when its bit is clear.
        first_words[word_index] = (~first_bits) & valid_mask;
        second_words[word_index] = (~second_bits) & valid_mask;
    }
}

#else

constexpr int SAMPLES_PER_CHUNK = 32;
constexpr int CHUNKS_PER_WORD = SAMPLES_PER_WORD / SAMPLES_PER_CHUNK;

// Expands eight bytes (32 samples) into 32 bits of each plane. In a byte the
// even bits are the second alleles and the odd bits the first; a plane keeps
// the allele present, which is the clear bit. valid_mask keeps the nibble bits
// of the samples that exist, so the unused codes of a row's last byte stay 0.
void expand_word(std::uint64_t raw, std::uint64_t valid_mask, bool little_endian_memory,
                 std::uint64_t& first, std::uint64_t& second) {
    if (!little_endian_memory) raw = __builtin_bswap64(raw);
    constexpr std::uint64_t EVEN_BITS = 0x5555555555555555;
    constexpr std::uint64_t PAIRS = 0x3333333333333333;
    constexpr std::uint64_t NIBBLES = 0x0f0f0f0f0f0f0f0f;
    // Moving the odd bits one place down lets both planes share the packing
    // steps: pairs of adjacent bits, then the four bits of each byte.
    std::uint64_t even = raw & EVEN_BITS;
    std::uint64_t odd = (raw >> 1) & EVEN_BITS;
    even = (even | (even >> 1)) & PAIRS;
    odd = (odd | (odd >> 1)) & PAIRS;
    even = (even | (even >> 2)) & NIBBLES;
    odd = (odd | (odd >> 2)) & NIBBLES;

    // Every byte now holds its four samples as a nibble; moving byte k's
    // nibble to bit 4k lines the samples of the word up.
    first = 0;
    second = 0;
    for (int byte_index = 0; byte_index < 8; byte_index++) {
        const int shift = 8 * byte_index;
        first |= ((odd >> shift) & 0xf) << (4 * byte_index);
        second |= ((even >> shift) & 0xf) << (4 * byte_index);
    }
    // An allele is present when its bit is clear.
    first = (~first) & valid_mask;
    second = (~second) & valid_mask;
}

// Decodes one marker row that was read as a whole. The row buffer is padded
// so that every 32-sample chunk that holds a sample can be loaded as a word.
void expand_row_scalar(const std::uint8_t* row, int individual_count, bool little_endian_memory,
                       std::uint64_t* first_words, std::uint64_t* second_words) {
    const int word_count = (individual_count + SAMPLES_PER_WORD - 1) / SAMPLES_PER_WORD;
    for (int word_index = 0; word_index < word_count; word_index++) {
        std::uint64_t first_word = 0;
        std::uint64_t second_word = 0;
        for (int chunk_index = 0; chunk_index < CHUNKS_PER_WORD; chunk_index++) {
            const int sample_base = word_index * SAMPLES_PER_WORD + chunk_index * SAMPLES_PER_CHUNK;
            if (sample_base >= individual_count) break;
            const int samples_left = std::min(SAMPLES_PER_CHUNK, individual_count - sample_base);
            // The mask keeps the nibbles of the full bytes and, in the last byte
            // used, its lowest bits alone.
            const std::uint64_t valid_mask = samples_left >= SAMPLES_PER_CHUNK
                                                 ? 0xFFFFFFFFULL
                                                 : ((1ULL << samples_left) - 1);
            std::uint64_t raw = 0;
            std::memcpy(&raw, row + static_cast<std::size_t>(sample_base) / 4, sizeof(raw));
            std::uint64_t first_chunk = 0;
            std::uint64_t second_chunk = 0;
            expand_word(raw, valid_mask, little_endian_memory, first_chunk, second_chunk);
            first_word |= first_chunk << (SAMPLES_PER_CHUNK * chunk_index);
            second_word |= second_chunk << (SAMPLES_PER_CHUNK * chunk_index);
        }
        first_words[word_index] = first_word;
        second_words[word_index] = second_word;
    }
}

#endif

} // namespace

void expand_bed_row(const std::uint8_t* row, int individual_count, bool little_endian_memory,
                    std::uint64_t* first_words, std::uint64_t* second_words) {
#if GCTA_SIMD_NEON && GCTA_CPU_LITTLE_ENDIAN
    (void)little_endian_memory;
    expand_row_neon(row, individual_count, first_words, second_words);
#else
    expand_row_scalar(row, individual_count, little_endian_memory, first_words, second_words);
#endif
}

} // namespace infra
