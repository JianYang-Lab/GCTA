#ifndef GCTA2_GENOTYPE_VECTOR_H
#define GCTA2_GENOTYPE_VECTOR_H

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace GenotypeVector {
    struct Input {
        const std::vector<int> &include;
        const std::vector<int> &keep;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        const std::vector<std::string> &allele1;
        const std::vector<std::string> &refA;
        const std::vector<double> &mu;
    };

    // Builds one marker's genotypes in keep order: observed calls use the
    // allele1/refA orientation, missing calls use mu. minus2p subtracts mu.
    void make(const Input &input, int includeIndex, bool resize, bool minus2p,
              Eigen::VectorXd &x);
    // Centers observed calls on mu and scales by snpStd; missing calls become 0.
    void makeStandardized(const Input &input, int includeIndex, bool resize,
                          double snpStd, Eigen::VectorXd &x);
}

#endif
