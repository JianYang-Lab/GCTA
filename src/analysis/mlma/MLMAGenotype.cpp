#include "analysis/mlma/MLMAGenotype.h"

#include "data/individual/GenotypeWordDecoder.hpp"

#include "infra/Logger.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <ostream>
#include <string>
#include <vector>

void mlma_genotype::recode(float* genotypes, const std::vector<int>& keep, const std::vector<int>& include,
                           bool dosage_flag, std::vector<std::vector<float>>& geno_dose,
                           const BitRows& snp1, const BitRows& snp2,
                           const std::vector<std::string>& allele1, const std::vector<std::string>& ref_a) {
    LOGGER << "Recoding genotypes (individual major mode) ..." << std::endl;
    const std::size_t num_indi = keep.size(), num_snp = include.size();

    if (dosage_flag) {
        #pragma omp parallel for
        for (std::size_t i = 0; i < num_indi; i++) {
            for (std::size_t j = 0; j < num_snp; j++) {
                if (geno_dose[keep[i]][include[j]] < 1e5) {
                    if (allele1[include[j]] == ref_a[include[j]]) genotypes[i * num_snp + j] = geno_dose[keep[i]][include[j]];
                    else genotypes[i * num_snp + j] = 2.0 - geno_dose[keep[i]][include[j]];
                } else genotypes[i * num_snp + j] = 1e6;
            }
            geno_dose[i].clear();
        }
        return;
    }

    // The allele comparison depends on the marker alone and used to run once
    // per sample inside the loops below.
    std::vector<std::uint8_t> counted(num_snp);
    for (std::size_t j = 0; j < num_snp; j++) {
        counted[j] = allele1[include[j]] == ref_a[include[j]];
    }

    if (!genotype_word::keep_is_identity(keep)) {
        #pragma omp parallel for
        for (std::size_t i = 0; i < num_indi; i++) {
            for (std::size_t j = 0; j < num_snp; j++) {
                const int marker = include[j];
                if (!snp1[marker][keep[i]] || snp2[marker][keep[i]]) {
                    const int code = static_cast<int>(snp1[marker][keep[i]]) +
                                     static_cast<int>(snp2[marker][keep[i]]);
                    if (counted[j]) {
                        genotypes[i * num_snp + j] = static_cast<float>(code);
                    } else {
                        genotypes[i * num_snp + j] = static_cast<float>(2.0 - static_cast<double>(code));
                    }
                } else {
                    genotypes[i * num_snp + j] = 1e6f;
                }
            }
        }
        return;
    }

    // The output is individual-major, so one decoded marker belongs to one
    // column spread over every row. Tiling a block of individuals (512 samples
    // are eight words, exactly one 64-byte line of every marker's plane)
    // against a block of markers keeps the matching segment of the output rows
    // resident while the bit planes are streamed once per tile. Individual
    // blocks are the parallel unit, not marker blocks, so each thread writes
    // complete rows and no two threads share an output cache line.
    constexpr std::size_t INDIVIDUAL_BLOCK = 512;
    constexpr std::size_t MARKER_BLOCK = 64;
    const std::size_t block_count = (num_indi + INDIVIDUAL_BLOCK - 1) / INDIVIDUAL_BLOCK;
    #pragma omp parallel for schedule(dynamic)
    for (std::size_t block = 0; block < block_count; block++) {
        const std::size_t first_individual = block * INDIVIDUAL_BLOCK;
        const std::size_t individual_count = std::min(INDIVIDUAL_BLOCK, num_indi - first_individual);
        const std::size_t first_word = first_individual / 64;
        const std::size_t block_words = (individual_count + 63) / 64;
        std::uint8_t codes[INDIVIDUAL_BLOCK];
        for (std::size_t first_marker = 0; first_marker < num_snp; first_marker += MARKER_BLOCK) {
            const std::size_t marker_end = std::min(first_marker + MARKER_BLOCK, num_snp);
            for (std::size_t j = first_marker; j < marker_end; j++) {
                const int marker = include[j];
                const BitRow& first = snp1[marker];
                const BitRow& second = snp2[marker];
                // A row may hold fewer words than the block spans, so the
                // decode stops at the row's word count and the samples beyond
                // it are filled as missing instead of read past the row's end.
                const std::size_t row_word_count = std::min(first.word_count(), second.word_count());
                const std::size_t decoded_words =
                    first_word < row_word_count ? std::min(block_words, row_word_count - first_word) : 0;
                for (std::size_t word_idx = 0; word_idx < decoded_words; word_idx++) {
                    genotype_word::decode_word(first.data()[first_word + word_idx],
                                               second.data()[first_word + word_idx],
                                               codes + 64 * word_idx);
                }
                // A row's last word can also hold fewer than 64 samples. Those
                // padding bits decode as zero, so bound the decoded samples by
                // the row size as well; clamping against the block and the
                // decoded words keeps the fill start inside the block.
                const std::size_t row_sample_count = std::min(first.size(), second.size());
                const std::size_t stored_samples =
                    first_individual < row_sample_count ? row_sample_count - first_individual : 0;
                const std::size_t decoded_samples =
                    std::min(individual_count, std::min(64 * decoded_words, stored_samples));
                std::fill(codes + decoded_samples, codes + individual_count, genotype_word::MISSING_CODE);
                if (counted[j]) {
                    for (std::size_t k = 0; k < individual_count; k++) {
                        const std::uint8_t code = codes[k];
                        genotypes[(first_individual + k) * num_snp + j] =
                            code == genotype_word::MISSING_CODE ? 1e6f : static_cast<float>(code);
                    }
                } else {
                    for (std::size_t k = 0; k < individual_count; k++) {
                        const std::uint8_t code = codes[k];
                        genotypes[(first_individual + k) * num_snp + j] =
                            code == genotype_word::MISSING_CODE
                                ? 1e6f
                                : static_cast<float>(2.0 - static_cast<double>(code));
                    }
                }
            }
        }
    }
}

void mlma_genotype::standardize(float* genotypes, std::vector<double>& sd_snp, bool miss_with_mu,
                                const std::vector<int>& keep, const std::vector<int>& include,
                                const std::vector<double>& mu, bool dosage_flag) {
    unsigned long i = 0, j = 0, k = 0, num_indi = keep.size(), num_snp = include.size();
    sd_snp.clear();
    sd_snp.resize(num_snp);
    if (dosage_flag) {
        #pragma omp parallel for private(i)
        for (j = 0; j < num_snp; j++) {
            for (i = 0; i < num_indi; i++) {
                double centered_value = genotypes[i * num_snp + j] - mu[include[j]];
                sd_snp[j] += centered_value * centered_value;
            }
            sd_snp[j] /= (num_indi - 1.0);
        }
    } else {
        for (j = 0; j < num_snp; j++) sd_snp[j] = mu[include[j]] * (1.0 - 0.5 * mu[include[j]]);
    }
    for (j = 0; j < num_snp; j++) {
        if (fabs(sd_snp[j]) < 1.0e-50) sd_snp[j] = 0.0;
        else sd_snp[j] = sqrt(1.0 / sd_snp[j]);
    }

    #pragma omp parallel for private(j, k)
    for (i = 0; i < num_indi; i++) {
        for (j = 0; j < num_snp; j++) {
            k = i * num_snp + j;
            if (genotypes[k] < 1e5) {
                genotypes[k] -= mu[include[j]];
                genotypes[k] *= sd_snp[j];
            } else if (miss_with_mu) genotypes[k] = 0.0;
        }
    }
}
