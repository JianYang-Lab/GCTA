#ifndef PCA_LOADING_H
#define PCA_LOADING_H

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace PCALoading {
    struct Input {
        const std::vector<int> &include;
        const std::vector<int> &keep;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        const std::vector<std::string> &firstAlleles;
        const std::vector<std::string> &referenceAlleles;
        const std::vector<std::string> &otherAlleles;
        const std::vector<std::string> &snpNames;
        const std::vector<double> &mu;
        const Eigen::MatrixXd &eigenvectors;
        const std::vector<double> &eigenvalues;
    };

    void write(const Input &input, const std::string &outputPrefix);
}

#endif
