#pragma once

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace genotype_vector {
struct Input {
    const std::vector<int>& include_;
    const std::vector<int>& keep_;
    const std::vector<std::vector<bool>>& snp1_;
    const std::vector<std::vector<bool>>& snp2_;
    const std::vector<std::string>& allele1_;
    const std::vector<std::string>& ref_a_;
    const std::vector<double>& mu_;
};

// Builds one marker's genotypes in keep order: observed calls use the
// allele1/refA orientation, missing calls use mu. minus2p subtracts mu.
void make(const Input& input, int include_index, bool resize, bool minus2p,
          Eigen::VectorXd& genotypes);
// Centers observed calls on mu and scales by snpStd; missing calls become 0.
void make_standardized(const Input& input, int include_index, bool resize,
                       double snp_std, Eigen::VectorXd& genotypes);
} // namespace genotype_vector
