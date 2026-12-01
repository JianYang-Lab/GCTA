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
        const std::vector<int> &sex;
        bool dosage;
    };

    // Fills X with observed calls in allele1/refA orientation and 1e6 for
    // missing values, returning whether any missing value was seen. Dosage
    // rows are cleared after use, matching the legacy destructive behavior.
    bool make(const Input &input, Eigen::MatrixXf &X);
    // Dominance coding: below 0.5 becomes 0, below 1.5 becomes mu, otherwise
    // 2*mu - 2; missing values stay 1e6.
    bool makeDominance(const Input &input, Eigen::MatrixXf &X);

    // Centers X on mu and optionally scales by per-SNP standard deviations.
    // Dosage uses the data-driven variance, bit planes use mu*(1 - mu/2).
    void standardize(const Input &input, Eigen::MatrixXf &X,
                     Eigen::VectorXd &sd_SNP, bool miss_with_mu, bool divid_by_std);
    // Scales male rows by sqrt(0.5) for the X-chromosome GRM.
    void scaleXchr(const Input &input, Eigen::MatrixXf &X, bool miss_with_mu);
    // Dominance standardization: subtracts mu^2/2 and applies the reciprocal
    // (or squared) sd. sd_SNP is resized, not zeroed, before accumulation.
    void standardizeDominance(const Input &input, Eigen::MatrixXf &X,
                              Eigen::VectorXd &sd_SNP, bool miss_with_mu, bool divid_by_std);

    // Subset variants over include[snpIndices[j]]. Missing calls are zero.
    // Returns false when snpIndices is empty, before touching X.
    bool makeSubset(const Input &input, const std::vector<int> &snpIndices,
                    bool dividByStd, Eigen::MatrixXf &X);
    // Dominance subset: subtracts mu^2/2 after dominance coding.
    bool makeDominanceSubset(const Input &input, const std::vector<int> &snpIndices,
                             bool dividByStd, Eigen::MatrixXf &X);
}

#endif
