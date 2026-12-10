#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

// Decodes the packed hard-call bit planes one 64-bit word at a time. The decoder
// is the one shared by the matrix, vector and MLMA readers: a 256-entry byte
// lookup table expands a byte of each plane into eight bytes of 0/1, and
// lane-wise arithmetic turns them into the sample codes. That keeps it portable
// (no SIMD intrinsics and no dependency on the machine's byte order), which the
// GCC, Apple Clang and MinGW builds all rely on.
namespace genotype_word {

// The code of a missing hard call. Observed calls are 0, 1 and 2, the number of
// set bits in the two planes.
constexpr std::uint8_t MISSING_CODE = 3;

// Whether keep lists the stored bit positions in their natural order, so output
// position i reads bit i of every row and the rows can be decoded word-wise.
inline bool keep_is_identity(const std::vector<int>& keep) {
    for (std::size_t i = 0; i < keep.size(); i++) {
        if (keep[i] != static_cast<int>(i)) return false;
    }
    return true;
}

namespace detail {

// Byte b's bit k becomes byte k of the returned word (0 or 1). The table is
// built once at first use; the lanes are 8-bit independent, so the extraction
// below does not depend on the machine's byte order.
inline const std::array<std::uint64_t, 256>& expanded_byte_bits() {
    static const std::array<std::uint64_t, 256> table = [] {
        std::array<std::uint64_t, 256> value{};
        for (std::size_t byte = 0; byte < value.size(); byte++) {
            std::uint64_t expanded = 0;
            for (std::size_t bit = 0; bit < 8; bit++) {
                if ((byte >> bit) & 1u) expanded |= std::uint64_t{1} << (8 * bit);
            }
            value[byte] = expanded;
        }
        return value;
    }();
    return table;
}

} // namespace detail

// Writes the 64 sample codes of one word of both planes to codes. Bit i of
// first and second is sample i, so (first, second) = (0, 0), (0, 1), (1, 1) and
// (1, 0) become codes[i] = 0, 1, 2 and MISSING_CODE.
inline void decode_word(std::uint64_t first, std::uint64_t second, std::uint8_t* codes) {
    const std::array<std::uint64_t, 256>& byte_bits = detail::expanded_byte_bits();
    for (std::size_t byte_index = 0; byte_index < 8; byte_index++) {
        const std::uint64_t first_bytes = byte_bits[(first >> (8 * byte_index)) & 0xff];
        const std::uint64_t second_bytes = byte_bits[(second >> (8 * byte_index)) & 0xff];
        // Every byte of the sum is one sample's code: first + second + two more
        // for a call with the first bit set and the second clear (missing).
        // Each lane is at most 3, so the addition cannot carry between lanes.
        const std::uint64_t code_bytes =
            first_bytes + second_bytes + ((first_bytes & ~second_bytes) << 1);
        for (std::size_t lane = 0; lane < 8; lane++) {
            codes[8 * byte_index + lane] = static_cast<std::uint8_t>(code_bytes >> (8 * lane));
        }
    }
}

} // namespace genotype_word
