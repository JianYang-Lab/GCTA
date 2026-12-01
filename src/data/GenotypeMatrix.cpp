#include "data/GenotypeMatrix.h"

namespace GenotypeMatrix {
    bool make(const Input &input, Eigen::MatrixXf &X) {
        bool have_mis = false;
        const unsigned long n = input.keep.size(), m = input.include.size();

        X.resize(0, 0);
        X.resize(n, m);
        #pragma omp parallel for
        for (unsigned long i = 0; i < n; i++) {
            if (input.dosage) {
                for (unsigned long j = 0; j < m; j++) {
                    const int marker = input.include[j];
                    if (input.genoDose[input.keep[i]][marker] < 1e5) {
                        if (input.allele1[marker] == input.refA[marker]) X(i, j) = input.genoDose[input.keep[i]][marker];
                        else X(i, j) = 2.0 - input.genoDose[input.keep[i]][marker];
                    } else {
                        X(i, j) = 1e6;
                        have_mis = true;
                    }
                }
                input.genoDose[i].clear();
            } else {
                for (unsigned long j = 0; j < m; j++) {
                    const int marker = input.include[j];
                    const int sample = input.keep[i];
                    if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                        if (input.allele1[marker] == input.refA[marker]) X(i, j) = input.snp1[marker][sample] + input.snp2[marker][sample];
                        else X(i, j) = 2.0 - (input.snp1[marker][sample] + input.snp2[marker][sample]);
                    } else {
                        X(i, j) = 1e6;
                        have_mis = true;
                    }
                }
            }
        }
        return have_mis;
    }

    bool makeDominance(const Input &input, Eigen::MatrixXf &X) {
        bool have_mis = false;
        const unsigned long n = input.keep.size(), m = input.include.size();

        X.resize(0, 0);
        X.resize(n, m);
        #pragma omp parallel for
        for (unsigned long i = 0; i < n; i++) {
            if (input.dosage) {
                for (unsigned long j = 0; j < m; j++) {
                    const int marker = input.include[j];
                    if (input.genoDose[input.keep[i]][marker] < 1e5) {
                        if (input.allele1[marker] == input.refA[marker]) X(i, j) = input.genoDose[input.keep[i]][marker];
                        else X(i, j) = 2.0 - input.genoDose[input.keep[i]][marker];
                        if (X(i, j) < 0.5) X(i, j) = 0.0;
                        else if (X(i, j) < 1.5) X(i, j) = input.mu[marker];
                        else X(i, j) = 2.0 * input.mu[marker] - 2.0;
                    } else {
                        X(i, j) = 1e6;
                        have_mis = true;
                    }
                }
                input.genoDose[i].clear();
            } else {
                for (unsigned long j = 0; j < m; j++) {
                    const int marker = input.include[j];
                    const int sample = input.keep[i];
                    if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                        if (input.allele1[marker] == input.refA[marker]) X(i, j) = input.snp1[marker][sample] + input.snp2[marker][sample];
                        else X(i, j) = 2.0 - (input.snp1[marker][sample] + input.snp2[marker][sample]);
                        if (X(i, j) < 0.5) X(i, j) = 0.0;
                        else if (X(i, j) < 1.5) X(i, j) = input.mu[marker];
                        else X(i, j) = 2.0 * input.mu[marker] - 2.0;
                    } else {
                        X(i, j) = 1e6;
                        have_mis = true;
                    }
                }
            }
        }
        return have_mis;
    }
}
