#pragma once

#include <cstddef>
#include <cstdint>

namespace infra {

struct SexGenoCounts {
    std::uint32_t even_ct_ = 0;
    std::uint32_t odd_ct_ = 0;
    std::uint32_t both_ct_ = 0;
    std::uint32_t even_ct_m_ = 0;
    std::uint32_t odd_ct_m_ = 0;
    std::uint32_t both_ct_m_ = 0;
};

// X-chromosome frequency counts. The gender mask is the complement of the
// expanded male bitmap (bit 2*k clear for a male, set for a female), so the
// *_m_ counts cover females only; male_het_ct_ counts the heterozygous male
// calls, which the frequency treats as half an allele each like freq-x.
struct XFreqCounts {
    std::uint32_t even_ct_ = 0;
    std::uint32_t odd_ct_ = 0;
    std::uint32_t both_ct_ = 0;
    std::uint32_t odd_ct_m_ = 0;
    std::uint32_t both_ct_m_ = 0;
    std::uint32_t male_het_ct_ = 0;
};

struct AutosomeFreqCounts {
    std::uint32_t even_ct_ = 0;
    std::uint32_t odd_ct_ = 0;
    std::uint32_t both_ct_ = 0;
};

// Popcount summaries of two-bit genotype words (32 samples per word, sample k
// at bit positions 2*k and 2*k+1) and gender masks whose sample k bits are
// tested at position 2*k. Defined in src/infra/arch/geno_word_counts.cpp.
SexGenoCounts count_sex_geno_words(const std::uint64_t* geno_words, const std::uint64_t* expanded_gender_mask,
                                   std::size_t word_count);
XFreqCounts count_x_freq_words(const std::uint64_t* geno_words, const std::uint64_t* expanded_gender_mask,
                               std::size_t word_count);
AutosomeFreqCounts count_autosome_freq_words(const std::uint64_t* geno_words, std::size_t word_count);

} // namespace infra
