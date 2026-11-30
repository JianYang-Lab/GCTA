#include "data/GenotypeVector.h"

namespace GenotypeVector {
    void make(const Input &input, int includeIndex, bool resize, bool minus2p,
              Eigen::VectorXd &x) {
        const int marker = input.include[includeIndex];
        if (resize) x.resize(input.keep.size());
        #pragma omp parallel for
        for (int i = 0; i < input.keep.size(); i++) {
            const int sample = input.keep[i];
            if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                if (input.allele1[marker] == input.refA[marker]) {
                    x[i] = input.snp1[marker][sample] + input.snp2[marker][sample];
                } else {
                    x[i] = 2.0 - (input.snp1[marker][sample] + input.snp2[marker][sample]);
                }
            } else {
                x[i] = input.mu[marker];
            }
            if (minus2p) x[i] -= input.mu[marker];
        }
    }

    void makeStandardized(const Input &input, int includeIndex, bool resize,
                          double snpStd, Eigen::VectorXd &x) {
        const int marker = input.include[includeIndex];
        if (resize) x.resize(input.keep.size());
        #pragma omp parallel for
        for (int i = 0; i < input.keep.size(); i++) {
            const int sample = input.keep[i];
            if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                if (input.allele1[marker] == input.refA[marker]) {
                    x[i] = input.snp1[marker][sample] + input.snp2[marker][sample];
                } else {
                    x[i] = 2.0 - (input.snp1[marker][sample] + input.snp2[marker][sample]);
                }
            } else {
                x[i] = input.mu[marker];
            }
            x[i] -= input.mu[marker];
            x[i] /= snpStd;
        }
    }
}
