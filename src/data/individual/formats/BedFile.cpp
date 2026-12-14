#include "data/individual/formats/BedFile.h"

#include <omp.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <istream>
#include <utility>
#include <vector>

#if defined(__ARM_NEON) && (!defined(__BYTE_ORDER__) || __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
#include <arm_neon.h>
#endif

namespace bed_file {
namespace {

constexpr int SAMPLES_PER_WORD = 64;

// The readers fetch a bounded run of marker rows at once and keep the output
// planes unchanged. A chunk holds at most MAX_WHOLE_ROW_CHUNK_BYTES bytes so
// its buffer is independent of file size.
constexpr std::size_t MAX_WHOLE_ROW_CHUNK_BYTES = 4 * 1024 * 1024;
constexpr int MAX_WHOLE_ROW_CHUNK_ROWS = 8192;
// The NEON decoder loads 16 bytes at a time and the scalar decoder 8, so the
// load that covers a row's last sample can reach this many bytes past the row;
// the chunk buffer keeps that much room after its last row.
constexpr std::size_t ROW_TAIL_PADDING = 15;

bool keeps_every_sample(const std::vector<int>& individual_mask, int individual_count,
                        int retained_individual_count) {
    return retained_individual_count == individual_count &&
           std::all_of(individual_mask.begin(), individual_mask.end(),
                       [](int value) { return value != 0; });
}

// Whether a marker row is packed least significant byte first in memory, which
// is the order the word expansion below reads it in.
bool little_endian() {
    const std::uint32_t one = 1;
    std::uint8_t first_byte = 0;
    std::memcpy(&first_byte, &one, sizeof(first_byte));
    return first_byte == 1;
}

#if defined(__ARM_NEON) && (!defined(__BYTE_ORDER__) || __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)

// Expands a whole row 16 bytes (64 samples) at a time. Each byte holds four
// two-bit codes; the packing steps gather one plane's codes into a nibble per
// byte and the unzip joins neighbouring nibbles into one byte, so bit k of
// each packed word is sample k of that word. The row buffer is padded, so a
// load may reach past the row's packed bytes; valid_mask clears the samples
// the row does not have. The compile-time guard fixes the host's byte order,
// so the scalar decoder's runtime flag is not used here.
void expand_row(const std::uint8_t* row, int individual_count, bool /*little_endian_memory*/,
                std::uint64_t* first_words, std::uint64_t* second_words) {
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
void expand_row(const std::uint8_t* row, int individual_count, bool little_endian_memory,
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

// Decodes the retained samples of one packed row. Gathers 64 kept samples per
// word, so unused bits after the last kept sample stay 0. In a byte the even
// bits are the second alleles and the odd bits the first; a plane keeps the
// allele present, which is the clear bit.
void expand_subset_row(const std::uint8_t* row, const std::vector<int>& kept_samples,
                       std::uint64_t* first_words, std::uint64_t* second_words) {
    const std::size_t sample_count = kept_samples.size();
    const std::size_t word_count = (sample_count + SAMPLES_PER_WORD - 1) / SAMPLES_PER_WORD;
    for (std::size_t word_index = 0; word_index < word_count; word_index++) {
        const std::size_t sample_base = word_index * SAMPLES_PER_WORD;
        const std::size_t word_samples =
            std::min<std::size_t>(SAMPLES_PER_WORD, sample_count - sample_base);
        std::uint64_t first_word = 0;
        std::uint64_t second_word = 0;
        for (std::size_t k = 0; k < word_samples; k++) {
            const int sample = kept_samples[sample_base + k];
            const int shift = 2 * (sample & 3);
            const std::uint8_t code = row[static_cast<std::size_t>(sample >> 2)];
            const std::uint64_t second = (code >> shift) & 1;
            const std::uint64_t first = (code >> (shift + 1)) & 1;
            // An allele is present when its bit is clear.
            first_word |= (first ^ 1) << k;
            second_word |= (second ^ 1) << k;
        }
        first_words[word_index] = first_word;
        second_words[word_index] = second_word;
    }
}

std::size_t row_bytes_for(int individual_count) {
    return (static_cast<std::size_t>(individual_count) + 3) / 4;
}

int whole_row_chunk_rows(int individual_count) {
    const std::size_t row_bytes = row_bytes_for(individual_count);
    if (row_bytes == 0) return MAX_WHOLE_ROW_CHUNK_ROWS;
    const std::size_t rows = std::max<std::size_t>(1, MAX_WHOLE_ROW_CHUNK_BYTES / row_bytes);
    return static_cast<int>(std::min<std::size_t>(rows, MAX_WHOLE_ROW_CHUNK_ROWS));
}

// Expands the retained rows of one packed chunk. The output index of each
// retained row is its index in the caller's planes, which the two lists map
// from the row's slot in the buffer. A sample subset gathers the kept samples
// of each row instead of expanding the row whole.
void expand_chunk(const std::uint8_t* rows, std::size_t row_bytes, int individual_count,
                  bool little_endian_memory, bool whole_rows, const std::vector<int>& kept_samples,
                  const std::vector<int>& slots, const std::vector<int>& outputs, BitRows& first,
                  BitRows& second) {
    const int count = static_cast<int>(slots.size());
    if (count == 0) return;
    const auto expand_slot = [&](int slot) {
        const std::uint8_t* row = rows + static_cast<std::size_t>(slots[slot]) * row_bytes;
        if (whole_rows) {
            expand_row(row, individual_count, little_endian_memory, first[outputs[slot]].data(),
                       second[outputs[slot]].data());
        } else {
            expand_subset_row(row, kept_samples, first[outputs[slot]].data(),
                              second[outputs[slot]].data());
        }
    };
    if (count == 1 || omp_get_max_threads() == 1) {
        for (int k = 0; k < count; k++) expand_slot(k);
        return;
    }
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < count; k++) expand_slot(k);
}

} // namespace

bool read_snp_major(std::istream& input, int snp_count, int individual_count,
                    const std::vector<int>& snp_mask,
                    const std::vector<int>& individual_mask,
                    int retained_snp_count, int retained_individual_count,
                    Planes& planes) {
    planes.first_.assign(retained_snp_count, BitRow(retained_individual_count));
    planes.second_.assign(retained_snp_count, BitRow(retained_individual_count));

    // Both paths read bounded chunks and expand them in parallel; a sample
    // subset only changes how each retained row is unpacked.
    const bool whole_rows =
        keeps_every_sample(individual_mask, individual_count, retained_individual_count);
    std::vector<int> kept_samples;
    if (!whole_rows) {
        kept_samples.reserve(static_cast<std::size_t>(retained_individual_count));
        for (int i = 0; i < individual_count; i++) {
            if (individual_mask[i]) kept_samples.push_back(i);
        }
    }

    // Reading stops after the last retained row, so trailing skipped rows are
    // never fetched. A retained row can sit past retained_snp_count, so the
    // mask itself bounds the search.
    const int row_limit = std::min(snp_count, static_cast<int>(snp_mask.size()));
    int last_row = -1;
    for (int row = row_limit - 1; row >= 0; row--) {
        if (snp_mask[row]) {
            last_row = row;
            break;
        }
    }
    if (last_row < 0) return true;

    const bool little_endian_memory = little_endian();
    const std::size_t row_bytes = row_bytes_for(individual_count);
    const int chunk_rows = whole_row_chunk_rows(individual_count);
    std::vector<std::uint8_t> rows(static_cast<std::size_t>(chunk_rows) * row_bytes +
                                   ROW_TAIL_PADDING);
    std::vector<int> slots;
    std::vector<int> outputs;
    slots.reserve(static_cast<std::size_t>(chunk_rows));
    outputs.reserve(static_cast<std::size_t>(chunk_rows));
    int snp_indx = 0;
    int next_row = 0;
    for (int chunk_start = 0; chunk_start <= last_row;) {
        while (next_row < chunk_start) next_row++;
        while (next_row < last_row && !snp_mask[next_row]) next_row++;
        // Skipping a gap seeks instead of streaming the skipped rows.
        if (next_row > chunk_start) {
            if (row_bytes > 0) {
                const std::size_t skip_rows = static_cast<std::size_t>(next_row - chunk_start);
                input.seekg(static_cast<std::streamoff>(skip_rows * row_bytes), std::ios::cur);
            }
            chunk_start = next_row;
        }
        const int chunk_count = std::min(chunk_rows, last_row + 1 - chunk_start);
        input.read(reinterpret_cast<char*>(rows.data()),
                   static_cast<std::streamsize>(static_cast<std::size_t>(chunk_count) * row_bytes));
        const std::size_t bytes_read = static_cast<std::size_t>(input.gcount());
        const int complete_rows =
            row_bytes == 0
                ? chunk_count
                : static_cast<int>(std::min<std::size_t>(bytes_read / row_bytes, chunk_count));
        slots.clear();
        outputs.clear();
        int next_snp = snp_indx;
        for (int slot = 0; slot < complete_rows; slot++) {
            if (!snp_mask[chunk_start + slot]) continue;
            slots.push_back(slot);
            outputs.push_back(next_snp++);
        }
        expand_chunk(rows.data(), row_bytes, individual_count, little_endian_memory, whole_rows,
                     kept_samples, slots, outputs, planes.first_, planes.second_);
        snp_indx = next_snp;
        // The chunk ends at or before last_row, which is retained, so a short
        // read always leaves a retained row unread.
        if (complete_rows != chunk_count) return false;
        chunk_start += chunk_count;
    }
    return true;
}

bool read_snp_major_indexed(std::istream& input,
                            const std::vector<std::pair<int, int>>& snp_pairs,
                            const std::vector<int>& individual_mask,
                            BitRows& first,
                            BitRows& second) {
    if (snp_pairs.empty()) return true;
    const int pair_count = static_cast<int>(snp_pairs.size());
    const int individual_count = static_cast<int>(individual_mask.size());
    const bool whole_rows =
        !first.empty() &&
        keeps_every_sample(individual_mask, individual_count,
                           static_cast<int>(first.front().size()));
    std::vector<int> kept_samples;
    if (!whole_rows) {
        kept_samples.reserve(individual_mask.size());
        for (int i = 0; i < individual_count; i++) {
            if (individual_mask[i]) kept_samples.push_back(i);
        }
    }

    const int last_row = snp_pairs.back().first;
    const bool little_endian_memory = little_endian();
    const std::size_t row_bytes = row_bytes_for(individual_count);
    const int chunk_rows = whole_row_chunk_rows(individual_count);
    std::vector<std::uint8_t> rows(static_cast<std::size_t>(chunk_rows) * row_bytes +
                                   ROW_TAIL_PADDING);
    std::vector<int> slots;
    std::vector<int> outputs;
    slots.reserve(static_cast<std::size_t>(chunk_rows));
    outputs.reserve(static_cast<std::size_t>(chunk_rows));
    int t1 = 0;
    for (int chunk_start = 0; t1 < pair_count && chunk_start <= last_row;) {
        const int next_row = snp_pairs[t1].first;
        // Skipping a gap seeks instead of streaming the skipped rows.
        if (next_row > chunk_start) {
            if (row_bytes > 0) {
                const std::size_t skip_rows = static_cast<std::size_t>(next_row - chunk_start);
                input.seekg(static_cast<std::streamoff>(skip_rows * row_bytes), std::ios::cur);
            }
            chunk_start = next_row;
        }
        const int chunk_count = std::min(chunk_rows, last_row + 1 - chunk_start);
        input.read(reinterpret_cast<char*>(rows.data()),
                   static_cast<std::streamsize>(static_cast<std::size_t>(chunk_count) * row_bytes));
        const std::size_t bytes_read = static_cast<std::size_t>(input.gcount());
        const int complete_rows =
            row_bytes == 0
                ? chunk_count
                : static_cast<int>(std::min<std::size_t>(bytes_read / row_bytes, chunk_count));
        slots.clear();
        outputs.clear();
        int next_pair = t1;
        for (int slot = 0; slot < complete_rows; slot++) {
            if (next_pair == pair_count || snp_pairs[next_pair].first != chunk_start + slot) continue;
            slots.push_back(slot);
            outputs.push_back(snp_pairs[next_pair].second);
            next_pair++;
        }
        expand_chunk(rows.data(), row_bytes, individual_count, little_endian_memory, whole_rows,
                     kept_samples, slots, outputs, first, second);
        t1 = next_pair;
        // Reading stops after the last requested row, so a short chunk always
        // leaves either that row or a later requested row unread.
        if (complete_rows != chunk_count) return false;
        chunk_start += chunk_count;
    }
    return true;
}
} // namespace bed_file
