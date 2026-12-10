#include "data/individual/GenotypeVector.h"

#include "data/individual/GenotypeWordDecoder.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace genotype_vector {
void make(const Input& input, int include_index, bool resize, bool minus2p,
          Eigen::VectorXd& genotypes) {
    const int marker = input.include_[include_index];
    if (resize) genotypes.resize(input.keep_.size());
    // The comparison depends on the marker alone and was executed once per
    // sample inside the loop.
    const bool counted_is_reference = input.allele1_[marker] == input.ref_a_[marker];
    const double mu = input.mu_[marker];
    if (genotype_word::keep_is_identity(input.keep_)) {
        const BitRow& first = input.snp1_[marker];
        const BitRow& second = input.snp2_[marker];
        const std::size_t num_samples = input.keep_.size();
        const std::size_t last_word = std::min((num_samples + 63) / 64,
                                               std::min(first.word_count(), second.word_count()));
        #pragma omp parallel for
        for (std::size_t word_idx = 0; word_idx < last_word; word_idx++) {
            std::uint8_t codes[64];
            genotype_word::decode_word(first.data()[word_idx], second.data()[word_idx], codes);
            const std::size_t base = 64 * word_idx;
            const std::size_t count = std::min<std::size_t>(64, num_samples - base);
            for (std::size_t lane = 0; lane < count; lane++) {
                const std::size_t i = base + lane;
                const std::uint8_t code = codes[lane];
                if (code != genotype_word::MISSING_CODE) {
                    if (counted_is_reference) genotypes[i] = code;
                    else genotypes[i] = 2.0 - static_cast<double>(code);
                } else {
                    genotypes[i] = mu;
                }
                if (minus2p) genotypes[i] -= mu;
            }
        }
    } else {
        #pragma omp parallel for
        for (std::size_t i = 0; i < input.keep_.size(); i++) {
            const int sample = input.keep_[i];
            if (!input.snp1_[marker][sample] || input.snp2_[marker][sample]) {
                if (counted_is_reference) {
                    genotypes[i] = input.snp1_[marker][sample] + input.snp2_[marker][sample];
                } else {
                    genotypes[i] = 2.0 - (input.snp1_[marker][sample] + input.snp2_[marker][sample]);
                }
            } else {
                genotypes[i] = mu;
            }
            if (minus2p) genotypes[i] -= mu;
        }
    }
}

void make_standardized(const Input& input, int include_index, bool resize,
                       double snp_std, Eigen::VectorXd& genotypes) {
    const int marker = input.include_[include_index];
    if (resize) genotypes.resize(input.keep_.size());
    // The comparison depends on the marker alone and was executed once per
    // sample inside the loop.
    const bool counted_is_reference = input.allele1_[marker] == input.ref_a_[marker];
    const double mu = input.mu_[marker];
    if (genotype_word::keep_is_identity(input.keep_)) {
        const BitRow& first = input.snp1_[marker];
        const BitRow& second = input.snp2_[marker];
        const std::size_t num_samples = input.keep_.size();
        const std::size_t last_word = std::min((num_samples + 63) / 64,
                                               std::min(first.word_count(), second.word_count()));
        #pragma omp parallel for
        for (std::size_t word_idx = 0; word_idx < last_word; word_idx++) {
            std::uint8_t codes[64];
            genotype_word::decode_word(first.data()[word_idx], second.data()[word_idx], codes);
            const std::size_t base = 64 * word_idx;
            const std::size_t count = std::min<std::size_t>(64, num_samples - base);
            for (std::size_t lane = 0; lane < count; lane++) {
                const std::size_t i = base + lane;
                const std::uint8_t code = codes[lane];
                if (code != genotype_word::MISSING_CODE) {
                    if (counted_is_reference) genotypes[i] = code;
                    else genotypes[i] = 2.0 - static_cast<double>(code);
                } else {
                    genotypes[i] = mu;
                }
                genotypes[i] -= mu;
                genotypes[i] /= snp_std;
            }
        }
    } else {
        #pragma omp parallel for
        for (std::size_t i = 0; i < input.keep_.size(); i++) {
            const int sample = input.keep_[i];
            if (!input.snp1_[marker][sample] || input.snp2_[marker][sample]) {
                if (counted_is_reference) {
                    genotypes[i] = input.snp1_[marker][sample] + input.snp2_[marker][sample];
                } else {
                    genotypes[i] = 2.0 - (input.snp1_[marker][sample] + input.snp2_[marker][sample]);
                }
            } else {
                genotypes[i] = mu;
            }
            genotypes[i] -= mu;
            genotypes[i] /= snp_std;
        }
    }
}
} // namespace genotype_vector
