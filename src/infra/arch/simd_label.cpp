#include "infra/architecture.h"
#include "infra/system_info.h"

#include <string>

std::string get_ss_evar() {
#if GCTA_SIMD_AVX512F
    return "avx512";
#elif GCTA_SIMD_AVX2
    return "avx2";
#elif GCTA_SIMD_AVX
    return "avx";
#elif GCTA_SIMD_SSE4_1
    return "sse4";
#elif GCTA_SIMD_SSE2
    return "sse2";
#elif GCTA_SIMD_NEON
    return "neon";
#else
    return "unknown";
#endif
}
