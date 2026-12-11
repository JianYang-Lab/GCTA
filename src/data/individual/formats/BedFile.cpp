#include "data/individual/formats/BedFile.h"

#include <algorithm>
#include <bitset>
#include <cstdint>
#include <cstring>
#include <istream>
#include <utility>
#include <vector>

namespace bed_file {
namespace {

constexpr int SAMPLES_PER_CHUNK = 32;
constexpr int SAMPLES_PER_WORD = 64;
constexpr int CHUNKS_PER_WORD = SAMPLES_PER_WORD / SAMPLES_PER_CHUNK;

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
            std::uint64_t valid_mask = 0;
            for (int byte_index = 0; byte_index < SAMPLES_PER_CHUNK / 4; byte_index++) {
                const int in_byte = samples_left - byte_index * 4;
                if (in_byte <= 0) break;
                const std::uint64_t sample_bits =
                    in_byte >= 4 ? 0xf : static_cast<std::uint64_t>((1u << in_byte) - 1);
                valid_mask |= sample_bits << (4 * byte_index);
            }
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

std::size_t row_bytes_padded(int individual_count) {
    const std::size_t row_bytes = (static_cast<std::size_t>(individual_count) + 3) / 4;
    return (row_bytes + sizeof(std::uint64_t) - 1) / sizeof(std::uint64_t) * sizeof(std::uint64_t);
}

} // namespace

bool read_snp_major(std::istream& input, int snp_count, int individual_count,
                    const std::vector<int>& snp_mask,
                    const std::vector<int>& individual_mask,
                    int retained_snp_count, int retained_individual_count,
                    Planes& planes) {
    planes.first_.assign(retained_snp_count, BitRow(retained_individual_count));
    planes.second_.assign(retained_snp_count, BitRow(retained_individual_count));

    // Every sample retained: a row is read as a whole and expanded word by
    // word. The per-sample path stays for a sample subset.
    const bool whole_rows = keeps_every_sample(individual_mask, individual_count, retained_individual_count);
    const bool little_endian_memory = whole_rows ? little_endian() : false;
    std::vector<std::uint8_t> row(whole_rows ? row_bytes_padded(individual_count) : 0);

    char ch;
    std::bitset<8> bits;
    int snp_indx = 0;
    for (int j = 0; j < snp_count; j++) {
        if (!snp_mask[j]) {
            if (whole_rows) {
                // A skipped row is consumed without a check, like the bytes below.
                input.ignore(static_cast<std::streamsize>((individual_count + 3) / 4));
            } else {
                for (int i = 0; i < individual_count; i += 4) input.read(&ch, 1);
            }
            continue;
        }
        if (whole_rows) {
            input.read(reinterpret_cast<char*>(row.data()),
                       static_cast<std::streamsize>((individual_count + 3) / 4));
            if (!input) return false;
            expand_row(row.data(), individual_count, little_endian_memory, planes.first_[snp_indx].data(),
                       planes.second_[snp_indx].data());
            if (snp_indx == retained_snp_count) break;
            snp_indx++;
            continue;
        }
        int indi_indx = 0;
        for (int i = 0; i < individual_count;) {
            input.read(&ch, 1);
            if (!input) return false;
            bits = ch;
            int k = 0;
            while (k < 7 && i < individual_count) {
                if (!individual_mask[i]) k += 2;
                else {
                    planes.second_[snp_indx][indi_indx] = !bits[k++];
                    planes.first_[snp_indx][indi_indx] = !bits[k++];
                    indi_indx++;
                }
                i++;
            }
        }
        if (snp_indx == retained_snp_count) break;
        snp_indx++;
    }
    return true;
}

bool read_snp_major_indexed(std::istream& input,
                            const std::vector<std::pair<int, int>>& snp_pairs,
                            const std::vector<int>& individual_mask,
                            BitRows& first,
                            BitRows& second) {
    const int pair_count = snp_pairs.size();
    const int individual_count = static_cast<int>(individual_mask.size());
    const bool whole_rows = !first.empty() &&
                            keeps_every_sample(individual_mask, individual_count,
                                               static_cast<int>(first.front().size()));
    const bool little_endian_memory = whole_rows ? little_endian() : false;
    std::vector<std::uint8_t> row(whole_rows ? row_bytes_padded(individual_count) : 0);

    char ch;
    std::bitset<8> bits;
    int t1 = 0;
    for (int j = 0; t1 < pair_count; j++) {
        if (j != snp_pairs[t1].first) {
            if (whole_rows) {
                input.ignore(static_cast<std::streamsize>((individual_count + 3) / 4));
            } else {
                for (int i = 0; i < individual_count; i += 4) input.read(&ch, 1);
            }
            continue;
        }
        const int snp_index = snp_pairs[t1].second;
        if (whole_rows) {
            input.read(reinterpret_cast<char*>(row.data()),
                       static_cast<std::streamsize>((individual_count + 3) / 4));
            if (!input) return false;
            expand_row(row.data(), individual_count, little_endian_memory, first[snp_index].data(),
                       second[snp_index].data());
            t1++;
            continue;
        }
        int indi_indx = 0;
        for (int i = 0; i < individual_count;) {
            input.read(&ch, 1);
            if (!input) return false;
            bits = ch;
            int k = 0;
            while (k < 7 && i < individual_count) {
                if (!individual_mask[i]) k += 2;
                else {
                    second[snp_index][indi_indx] = !bits[k++];
                    first[snp_index][indi_indx] = !bits[k++];
                    indi_indx++;
                }
                i++;
            }
        }
        t1++;
    }
    return true;
}
} // namespace bed_file
