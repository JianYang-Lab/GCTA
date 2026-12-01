#ifndef GCTA2_GENOTYPE_MATRIX_H
#define GCTA2_GENOTYPE_MATRIX_H

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace GenotypeMatrix {
    struct Input {
        const std::vector<int> &include;
        const std::vector<int> &keep;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        std::vector<std::vector<float>> &genoDose;
        const std::vector<std::string> &allele1;
        const std::vector<std::string> &refA;
        const std::vector<double> &mu;
        bool dosage;
    };

    // Fills X with observed calls in allele1/refA orientation and 1e6 for
    // missing values, returning whether any missing value was seen. Dosage
    // rows are cleared after use, matching the legacy destructive behavior.
    bool make(const Input &input, Eigen::MatrixXf &X);
    // Dominance coding: below 0.5 becomes 0, below 1.5 becomes mu, otherwise
    // 2*mu - 2; missing values stay 1e6.
    bool makeDominance(const Input &input, Eigen::MatrixXf &X);
}

#endif
