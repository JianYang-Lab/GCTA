#pragma once

#include <cstdint>

namespace infra {

// Adds popcount(sample_miss[i]) to sub_miss[i] for i in [0, count).
void accumulate_sample_missing_counts(std::uint32_t* sub_miss, const std::uintptr_t* sample_miss, int count);

// Accumulates pairwise intersection popcounts of cur_cmask into packed
// lower-triangle rows: for each index_pair1 in [grm_index_from, grm_index_to],
// entries [0, index_pair1] at the current cursor receive
// popcount(cur_cmask[index_pair1] & cur_cmask[j]) and the cursor then advances
// by index_pair1 + 1. Defined in src/infra/arch/mask_counts.cpp.
void accumulate_pair_missing_counts(int grm_index_from, int grm_index_to,
                                    const std::uintptr_t* cur_cmask, std::uint32_t* pair_counts_pointer);

} // namespace infra
