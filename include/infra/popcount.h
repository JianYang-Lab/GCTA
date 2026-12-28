#pragma once

#include <cstdint>

namespace infra {

// The number of set bits in a 64-bit word, returning int like __builtin_popcountll.
// Non-MSVC compilers inline the popcount builtin in the caller so hot loops keep
// their original code generation without a function boundary. MSVC uses the
// out-of-line definition in src/infra/arch/popcount.cpp so the vendor intrinsic
// header and intrinsic stay inside an arch kernel. _MSC_VER selects only the
// compiler vendor, not a CPU/SIMD feature.
#if defined(_MSC_VER)
int popcount64(std::uint64_t word);
#else
inline int popcount64(std::uint64_t word) {
    return __builtin_popcountll(word);
}
#endif

} // namespace infra
