#pragma once

#include <cstdint>

#if defined(__ARM_NEON) && defined(__ARM_FEATURE_CRYPTO)
#include <arm_neon.h>
#endif

namespace infra {

#if defined(__has_builtin)
#define GCTA_HAS_BUILTIN_BITREVERSE64 __has_builtin(__builtin_bitreverse64)
#else
#define GCTA_HAS_BUILTIN_BITREVERSE64 0
#endif

// Reverses all 64 bits of word. Uses the single-cycle hardware instruction
// (RBIT on ARM64) when the compiler exposes __builtin_bitreverse64.
inline std::uint64_t reverse_bits64(std::uint64_t value) {
#if GCTA_HAS_BUILTIN_BITREVERSE64
    return __builtin_bitreverse64(value);
#else
    std::uint64_t xor_diff = 0;
    value = (value << 32) | (value >> 32);
    value = ((value & 0x0001FFFF0001FFFFULL) << 15) | ((value & 0xFFFE0000FFFE0000ULL) >> 17);
    xor_diff = (value ^ (value >> 10)) & 0x003F801F003F801FULL;
    value = (xor_diff | (xor_diff << 10)) ^ value;
    xor_diff = (value ^ (value >> 4)) & 0x0E0384210E038421ULL;
    value = (xor_diff | (xor_diff << 4)) ^ value;
    xor_diff = (value ^ (value >> 2)) & 0x2248884222488842ULL;
    value = (xor_diff | (xor_diff << 2)) ^ value;
    return value;
#endif
}

#undef GCTA_HAS_BUILTIN_BITREVERSE64

// Scatters the 32 bits of value to even bit positions (0, 2, ..., 62), leaving
// odd positions clear. Over GF(2), squaring a polynomial inserts a zero between
// every bit, so ARM64 polynomial multiply (PMULL) computes this in one
// instruction without a lookup table.
inline std::uint64_t interleave_zeros32(std::uint32_t value) {
#if defined(__ARM_NEON) && defined(__ARM_FEATURE_CRYPTO)
    const poly64_t poly = static_cast<poly64_t>(value);
    return static_cast<std::uint64_t>(vmull_p64(poly, poly));
#else
    std::uint64_t expanded = value;
    expanded = (expanded | (expanded << 16)) & 0x0000FFFF0000FFFFULL;
    expanded = (expanded | (expanded << 8)) & 0x00FF00FF00FF00FFULL;
    expanded = (expanded | (expanded << 4)) & 0x0F0F0F0F0F0F0F0FULL;
    expanded = (expanded | (expanded << 2)) & 0x3333333333333333ULL;
    expanded = (expanded | (expanded << 1)) & 0x5555555555555555ULL;
    return expanded;
#endif
}

} // namespace infra
