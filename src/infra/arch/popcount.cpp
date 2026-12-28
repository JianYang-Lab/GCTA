#include "infra/architecture.h"
#include "infra/popcount.h"

#include <cstdint>

#if GCTA_ISA_MSVC_POPCNT
#include <intrin.h>

namespace infra {

int popcount64(std::uint64_t word) {
    return static_cast<int>(__popcnt64(word));
}

} // namespace infra
#endif
