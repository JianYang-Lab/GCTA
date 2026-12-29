#include "infra/architecture.h"
#include "infra/bit_ops.h"

#include <cstdint>

#if GCTA_SIMD_NEON_CRYPTO
#include <arm_neon.h>
#endif
#if GCTA_ISA_X86_BMI2_DISPATCH
#include <x86intrin.h>
#endif
#if GCTA_ISA_WIN64_BITSCAN
#include <intrin.h>
#endif

namespace infra {

namespace detail {

// Kept unconditionally compilable: the fallback is a plain scalar loop, so a
// test can call it on a host whose dispatch selects a different kernel.
std::uint64_t interleave_zeros32_swar(std::uint32_t value) {
    std::uint64_t expanded = value;
    expanded = (expanded | (expanded << 16)) & 0x0000FFFF0000FFFFULL;
    expanded = (expanded | (expanded << 8)) & 0x00FF00FF00FF00FFULL;
    expanded = (expanded | (expanded << 4)) & 0x0F0F0F0F0F0F0F0FULL;
    expanded = (expanded | (expanded << 2)) & 0x3333333333333333ULL;
    expanded = (expanded | (expanded << 1)) & 0x5555555555555555ULL;
    return expanded;
}

} // namespace detail

#if GCTA_ISA_X86_BMI2_DISPATCH
namespace {

__attribute__((target("bmi2")))
std::uint64_t
interleave_zeros32_bmi2(std::uint32_t value) {
    return _pdep_u64(value, 0x5555555555555555U);
}

} // namespace

std::uint64_t interleave_zeros32(std::uint32_t value) {
    // Neither two target() definitions nor target_clones worked here: the
    // former emitted no IFUNC resolver in a translation unit with no caller,
    // leaving the pdep clone uncalled, and the latter compiles one body for
    // every clone so _pdep_u64 fails the default clone's target check. The
    // function-local static initialises once, safely across threads.
    static std::uint64_t (*const kernel)(std::uint32_t) =
        __builtin_cpu_supports("bmi2") ? &interleave_zeros32_bmi2 : &detail::interleave_zeros32_swar;
    return kernel(value);
}
#elif GCTA_SIMD_NEON_CRYPTO
// Over GF(2), squaring a polynomial inserts a zero between every bit, so ARM64
// polynomial multiply (PMULL) scatters the 32 bits in one instruction.
std::uint64_t interleave_zeros32(std::uint32_t value) {
    const poly64_t poly = static_cast<poly64_t>(value);
    return static_cast<std::uint64_t>(vmull_p64(poly, poly));
}
#else
std::uint64_t interleave_zeros32(std::uint32_t value) {
    return detail::interleave_zeros32_swar(value);
}
#endif

#if GCTA_ISA_WIN64_BITSCAN
std::uint32_t count_trailing_zeros64(std::uint64_t value) {
    unsigned long trailing_zeros = 0;
    _BitScanForward64(&trailing_zeros, value);
    return static_cast<std::uint32_t>(trailing_zeros);
}
#else
std::uint32_t count_trailing_zeros64(std::uint64_t value) {
    return static_cast<std::uint32_t>(__builtin_ctzll(value));
}
#endif

} // namespace infra
