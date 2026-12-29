#include "infra/architecture.h"
#include "infra/geno_word_counts.h"
#include "infra/popcount.h"

#include <cstddef>
#include <cstdint>

namespace infra {
namespace {

constexpr std::uint64_t GENO_LOW_BIT_MASK = 6148914691236517205UL;

} // namespace

#if GCTA_ISA_POPCNT_CLONES
__attribute__((target_clones("default", "popcnt")))
#endif
SexGenoCounts count_sex_geno_words(const std::uint64_t* geno_words, const std::uint64_t* expanded_gender_mask,
                                   std::size_t word_count) {
    SexGenoCounts counts;
    for (std::size_t i = 0; i < word_count; i++) {
        const std::uint64_t mask_gender = expanded_gender_mask[i];
        const std::uint64_t geno_word = geno_words[i];
        const std::uint64_t geno_high = GENO_LOW_BIT_MASK & (geno_word >> 1);
        const std::uint64_t geno_low = geno_word & GENO_LOW_BIT_MASK;
        const std::uint64_t geno_both = geno_word & geno_high;
        counts.odd_ct_ += static_cast<std::uint32_t>(infra::popcount64(geno_low));
        counts.even_ct_ += static_cast<std::uint32_t>(infra::popcount64(geno_high));
        counts.both_ct_ += static_cast<std::uint32_t>(infra::popcount64(geno_both));
        counts.even_ct_m_ += static_cast<std::uint32_t>(infra::popcount64(geno_high & mask_gender));
        counts.odd_ct_m_ += static_cast<std::uint32_t>(infra::popcount64(geno_low & mask_gender));
        counts.both_ct_m_ += static_cast<std::uint32_t>(infra::popcount64(geno_both & mask_gender));
    }
    return counts;
}

#if GCTA_ISA_POPCNT_CLONES
__attribute__((target_clones("default", "popcnt")))
#endif
XFreqCounts count_x_freq_words(const std::uint64_t* geno_words, const std::uint64_t* expanded_gender_mask,
                               std::size_t word_count) {
    XFreqCounts counts;
    for (std::size_t i = 0; i < word_count; i++) {
        const std::uint64_t mask_gender = expanded_gender_mask[i];
        const std::uint64_t geno_word = geno_words[i];
        const std::uint64_t geno_high = GENO_LOW_BIT_MASK & (geno_word >> 1);
        const std::uint64_t geno_low = geno_word & GENO_LOW_BIT_MASK;
        const std::uint64_t geno_both = geno_word & geno_high;
        counts.odd_ct_ += static_cast<std::uint32_t>(infra::popcount64(geno_low));
        counts.even_ct_ += static_cast<std::uint32_t>(infra::popcount64(geno_high));
        counts.both_ct_ += static_cast<std::uint32_t>(infra::popcount64(geno_both));
        counts.odd_ct_m_ += static_cast<std::uint32_t>(infra::popcount64(geno_low & mask_gender));
        counts.both_ct_m_ += static_cast<std::uint32_t>(infra::popcount64(geno_both & mask_gender));
        // A heterozygous call carries the high bit only, and the mask is
        // clear at the low bit of a male.
        counts.male_het_ct_ += static_cast<std::uint32_t>(infra::popcount64(geno_high & ~geno_low & ~mask_gender));
    }
    return counts;
}

#if GCTA_ISA_POPCNT_CLONES
__attribute__((target_clones("default", "popcnt")))
#endif
AutosomeFreqCounts count_autosome_freq_words(const std::uint64_t* geno_words, std::size_t word_count) {
    AutosomeFreqCounts counts;
    for (std::size_t i = 0; i < word_count; i++) {
        const std::uint64_t geno_word = geno_words[i];
        const std::uint64_t geno_high = GENO_LOW_BIT_MASK & (geno_word >> 1);
        const std::uint64_t geno_low = geno_word & GENO_LOW_BIT_MASK;
        const std::uint64_t geno_both = geno_word & geno_high;
        counts.odd_ct_ += static_cast<std::uint32_t>(infra::popcount64(geno_low));
        counts.even_ct_ += static_cast<std::uint32_t>(infra::popcount64(geno_high));
        counts.both_ct_ += static_cast<std::uint32_t>(infra::popcount64(geno_both));
    }
    return counts;
}

} // namespace infra
