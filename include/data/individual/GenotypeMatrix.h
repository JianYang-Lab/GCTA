#pragma once

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace genotype_matrix {
struct Input {
    const std::vector<int>& include_;
    const std::vector<int>& keep_;
    const std::vector<std::vector<bool>>& snp1_;
    const std::vector<std::vector<bool>>& snp2_;
    std::vector<std::vector<float>>& geno_dose_;
    const std::vector<std::string>& allele1_;
    const std::vector<std::string>& ref_a_;
    const std::vector<double>& mu_;
    const std::vector<int>& sex_;
    bool dosage_;
};

// Fills genotypes with observed calls in allele1/refA orientation and 1e6 for
// missing values, returning whether any missing value was seen. Dosage rows
// are indexed by sample and the rows of the kept samples are cleared after
// use, matching the legacy destructive behavior; with a non-prefix keep_ the
// rows of the other samples stay untouched.
bool make(const Input& input, Eigen::MatrixXf& genotypes);
// Dominance coding: below 0.5 becomes 0, below 1.5 becomes mu, otherwise
// 2*mu - 2; missing values stay 1e6.
bool make_dominance(const Input& input, Eigen::MatrixXf& genotypes);

// Centers genotypes on mu and optionally scales by per-SNP standard deviations.
// Dosage uses the data-driven variance, bit planes use mu*(1 - mu/2).
void standardize(const Input& input, Eigen::MatrixXf& genotypes,
                 Eigen::VectorXd& sd_snp, bool miss_with_mu, bool divid_by_std);
// Scales male rows by sqrt(0.5) for the X-chromosome GRM.
void scale_xchr(const Input& input, Eigen::MatrixXf& genotypes, bool miss_with_mu);
// Dominance standardization: subtracts mu^2/2 and applies the reciprocal
// (or squared) sd. With dosages, sd_snp is resized and zeroed before the
// variance accumulates; with bit planes every entry is assigned.
void standardize_dominance(const Input& input, Eigen::MatrixXf& genotypes,
                           Eigen::VectorXd& sd_snp, bool miss_with_mu, bool divid_by_std);

// Subset variants over include[snpIndices[j]]. Missing calls are zero.
// Returns false when snpIndices is empty, before touching genotypes.
bool make_subset(const Input& input, const std::vector<int>& snp_indices,
                 bool divid_by_std, Eigen::MatrixXf& genotypes);
// Dominance subset: subtracts mu^2/2 after dominance coding.
bool make_dominance_subset(const Input& input, const std::vector<int>& snp_indices,
                           bool divid_by_std, Eigen::MatrixXf& genotypes);
} // namespace genotype_matrix
