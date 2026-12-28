#pragma once

#include <cstddef>
#include <cstdint>

namespace infra {

// Maximum number of bytes past a row's packed bytes that expand_bed_row may
// reach with one load (a 16-byte vector load covering the last sample of a row
// reads at most 15 bytes past the row's packed bytes).
constexpr std::size_t BED_ROW_TAIL_PADDING = 15;

// Expands one whole SNP-major BED row (four two-bit codes per byte, an allele
// present when its bit is clear) into 64-sample first- and second-allele words,
// with bits past individual_count clear. The row buffer must have at least
// BED_ROW_TAIL_PADDING readable bytes after its packed bytes. Defined in
// src/infra/arch/bed_decode.cpp (NEON on little-endian NEON targets, scalar SWAR
// otherwise). A row with individual_count == 0 writes no words.
void expand_bed_row(const std::uint8_t* row, int individual_count, bool little_endian_memory,
                    std::uint64_t* first_words, std::uint64_t* second_words);

} // namespace infra
