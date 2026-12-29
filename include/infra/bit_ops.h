#pragma once

#include <cstdint>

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
// odd positions clear. Defined in src/infra/arch/bit_ops.cpp, which selects
// ARM64 PMULL, Linux x86 BMI2 multiversioning or the scalar SWAR expansion.
std::uint64_t interleave_zeros32(std::uint32_t value);

// Number of trailing zero bits of a nonzero value. Defined in
// src/infra/arch/bit_ops.cpp with the target's instruction or multiversioning.
std::uint32_t count_trailing_zeros64(std::uint64_t value);

namespace detail {

// The software fallback of interleave_zeros32. Declared here so a test can
// exercise it on a host whose runtime dispatch would choose another kernel.
std::uint64_t interleave_zeros32_swar(std::uint32_t value);

} // namespace detail

} // namespace infra
