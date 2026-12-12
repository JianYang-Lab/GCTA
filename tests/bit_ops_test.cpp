#include "infra/aligned_memory.h"
#include "infra/bit_ops.hpp"

#include <cstdint>
#include <iostream>

namespace {

std::uint64_t reference_reverse(std::uint64_t value) {
    std::uint64_t result = 0;
    for (int i = 0; i < 64; i++) {
        if ((value >> i) & 1ULL) result |= 1ULL << (63 - i);
    }
    return result;
}

std::uint64_t reference_interleave(std::uint32_t value) {
    std::uint64_t result = 0;
    for (int i = 0; i < 32; i++) {
        if ((value >> i) & 1U) result |= 1ULL << (2 * i);
    }
    return result;
}

} // namespace

int main() {
    for (const std::uint64_t sample :
         {0ULL, 1ULL, 0x8000000000000000ULL, 0x0123456789ABCDEFULL, 0xFFFFFFFFFFFFFFFFULL, 0xAAAAAAAAAAAAAAAAULL}) {
        if (infra::reverse_bits64(sample) != reference_reverse(sample)) {
            std::cerr << "reverse_bits64 mismatch for " << sample << std::endl;
            return 1;
        }
    }
    for (std::uint64_t i = 0; i < 4096; i++) {
        const std::uint64_t word = i * 6364136223846793005ULL + 1442695040888963407ULL;
        if (infra::reverse_bits64(word) != reference_reverse(word)) return 1;
        const std::uint32_t low = static_cast<std::uint32_t>(word);
        if (infra::interleave_zeros32(low) != reference_interleave(low)) return 1;
    }

    const std::size_t line = infra::cache_line_size();
    if (line < 64 || (line & (line - 1)) != 0) {
        std::cerr << "invalid cache_line_size: " << line << std::endl;
        return 1;
    }
    return 0;
}
