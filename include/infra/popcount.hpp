#pragma once

#include <cstdint>

#if defined(_MSC_VER)
#include <intrin.h>
#endif

namespace infra {

// The number of set bits in a 64-bit word, taken from the compiler's own
// instruction. It returns int like the GCC and Clang built-in, so every
// caller keeps the arithmetic it had with the direct call.
inline int popcount64(std::uint64_t word) {
#if defined(_MSC_VER)
    return static_cast<int>(__popcnt64(word));
#else
    return __builtin_popcountll(word);
#endif
}

} // namespace infra
