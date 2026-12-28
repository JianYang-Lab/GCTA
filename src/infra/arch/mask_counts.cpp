#include "infra/architecture.h"
#include "infra/mask_counts.h"
#include "infra/popcount.h"

#include <cstdint>

#if GCTA_SIMD_NEON
#include <arm_neon.h>
#endif

namespace infra {

#if GCTA_ISA_POPCNT_CLONES
__attribute__((target_clones("default", "popcnt")))
#endif
void accumulate_sample_missing_counts(std::uint32_t* sub_miss, const std::uintptr_t* sample_miss, int count) {
    for (int i = 0; i < count; i++) {
        sub_miss[i] += static_cast<std::uint32_t>(infra::popcount64(sample_miss[i]));
    }
}

#if GCTA_ISA_POPCNT_CLONES
__attribute__((target_clones("default", "popcnt")))
#endif
void accumulate_pair_missing_counts(int grm_index_from, int grm_index_to, const std::uintptr_t* cur_cmask,
                                    std::uint32_t* pair_counts_pointer) {
#if GCTA_SIMD_NEON
    static_assert(sizeof(std::uintptr_t) == sizeof(std::uint64_t),
                  "NEON popcount reads uintptr_t masks as 64-bit words");
#endif
    const std::uintptr_t* p_cmask1 = cur_cmask + grm_index_from;
    for (int index_pair1 = grm_index_from; index_pair1 != grm_index_to + 1; index_pair1++) {
        const std::uintptr_t* p_cmask2 = cur_cmask;
        std::uintptr_t cmask1 = *p_cmask1++;
        if (cmask1) {
#if GCTA_SIMD_NEON
            const int pair_count = index_pair1 + 1;
            const uint64x2_t mask1_vec = vdupq_n_u64(cmask1);
            int j = 0;
            for (; j + 4 <= pair_count; j += 4) {
                const uint64x2_t both01 =
                    vandq_u64(mask1_vec, vld1q_u64(reinterpret_cast<const std::uint64_t*>(p_cmask2 + j)));
                const uint64x2_t both23 =
                    vandq_u64(mask1_vec, vld1q_u64(reinterpret_cast<const std::uint64_t*>(p_cmask2 + j + 2)));
                const uint8x16_t cnt01 = vcntq_u8(vreinterpretq_u8_u64(both01));
                const uint8x16_t cnt23 = vcntq_u8(vreinterpretq_u8_u64(both23));
                const uint32x4_t pop4 = vpaddlq_u16(vpaddlq_u8(vpaddq_u8(cnt01, cnt23)));
                vst1q_u32(pair_counts_pointer + j, vaddq_u32(vld1q_u32(pair_counts_pointer + j), pop4));
            }
            for (; j < pair_count; j++) {
                pair_counts_pointer[j] += static_cast<std::uint32_t>(infra::popcount64(cmask1 & p_cmask2[j]));
            }
            pair_counts_pointer += pair_count;
#else
            for (int index_pair2 = 0; index_pair2 != index_pair1 + 1; index_pair2++) {
                std::uintptr_t cmask2 = *p_cmask2++;
                if (cmask2) {
                    std::uintptr_t cmask = cmask1 & cmask2;
                    if (cmask) {
                        *pair_counts_pointer += static_cast<std::uint32_t>(infra::popcount64(cmask));
                    }
                }
                pair_counts_pointer++;
            }
#endif
        } else {
            pair_counts_pointer += index_pair1 + 1;
        }
    }
}

} // namespace infra
