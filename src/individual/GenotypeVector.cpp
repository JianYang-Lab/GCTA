#include "individual/GenotypeVector.h"

#include <Eigen/Dense>

namespace GenotypeVector {
void make(const Input& input, int includeIndex, bool resize, bool minus2p,
          Eigen::VectorXd& genotypes) {
    const int marker = input.include[includeIndex];
    if (resize) genotypes.resize(input.keep.size());
    #pragma omp parallel for
    for (std::size_t i = 0; i < input.keep.size(); i++) {
        const int sample = input.keep[i];
        if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
            if (input.allele1[marker] == input.refA[marker]) {
                genotypes[i] = input.snp1[marker][sample] + input.snp2[marker][sample];
            } else {
                genotypes[i] = 2.0 - (input.snp1[marker][sample] + input.snp2[marker][sample]);
            }
        } else {
            genotypes[i] = input.mu[marker];
        }
        if (minus2p) genotypes[i] -= input.mu[marker];
    }
}

void makeStandardized(const Input& input, int includeIndex, bool resize,
                      double snpStd, Eigen::VectorXd& genotypes) {
    const int marker = input.include[includeIndex];
    if (resize) genotypes.resize(input.keep.size());
    #pragma omp parallel for
    for (std::size_t i = 0; i < input.keep.size(); i++) {
        const int sample = input.keep[i];
        if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
            if (input.allele1[marker] == input.refA[marker]) {
                genotypes[i] = input.snp1[marker][sample] + input.snp2[marker][sample];
            } else {
                genotypes[i] = 2.0 - (input.snp1[marker][sample] + input.snp2[marker][sample]);
            }
        } else {
            genotypes[i] = input.mu[marker];
        }
        genotypes[i] -= input.mu[marker];
        genotypes[i] /= snpStd;
    }
}
} // namespace GenotypeVector
