#pragma once

#include <cstdint>

namespace infra {

// Reverses all 64 bits of value. Defined in src/infra/arch/bit_ops.cpp, which
// selects the compiler's __builtin_bitreverse64 (RBIT on ARM64) or the scalar
// SWAR fallback.
std::uint64_t reverse_bits64(std::uint64_t value);

// Scatters the 32 bits of value to even bit positions (0, 2, ..., 62), leaving
// odd positions clear. Defined in src/infra/arch/bit_ops.cpp, which selects
// ARM64 PMULL, Linux x86 BMI2 multiversioning or the scalar SWAR expansion.
std::uint64_t interleave_zeros32(std::uint32_t value);

// Number of trailing zero bits of a nonzero value. Defined in
// src/infra/arch/bit_ops.cpp with the target's instruction or multiversioning.
std::uint32_t count_trailing_zeros64(std::uint64_t value);

namespace detail {

// The software fallback of reverse_bits64. Declared here so a test can
// exercise it on a host whose compiler provides the builtin.
std::uint64_t reverse_bits64_swar(std::uint64_t value);

// The software fallback of interleave_zeros32. Declared here so a test can
// exercise it on a host whose runtime dispatch would choose another kernel.
std::uint64_t interleave_zeros32_swar(std::uint32_t value);

} // namespace detail

} // namespace infra
