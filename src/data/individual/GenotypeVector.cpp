#include "data/individual/GenotypeVector.h"

#include <Eigen/Dense>

namespace genotype_vector {
void make(const Input& input, int include_index, bool resize, bool minus2p,
          Eigen::VectorXd& genotypes) {
    const int marker = input.include_[include_index];
    if (resize) genotypes.resize(input.keep_.size());
    // The comparison depends on the marker alone and was executed once per
    // sample inside the loop.
    const bool counted_is_reference = input.allele1_[marker] == input.ref_a_[marker];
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
            genotypes[i] = input.mu_[marker];
        }
        if (minus2p) genotypes[i] -= input.mu_[marker];
    }
}

void make_standardized(const Input& input, int include_index, bool resize,
                       double snp_std, Eigen::VectorXd& genotypes) {
    const int marker = input.include_[include_index];
    if (resize) genotypes.resize(input.keep_.size());
    // The comparison depends on the marker alone and was executed once per
    // sample inside the loop.
    const bool counted_is_reference = input.allele1_[marker] == input.ref_a_[marker];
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
            genotypes[i] = input.mu_[marker];
        }
        genotypes[i] -= input.mu_[marker];
        genotypes[i] /= snp_std;
    }
}
} // namespace genotype_vector
