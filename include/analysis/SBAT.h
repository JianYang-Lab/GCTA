#ifndef SBAT_H
#define SBAT_H

#include <Eigen/Dense>

#include <vector>

namespace SBAT {
    struct Result {
        Eigen::MatrixXf correlation;
        std::vector<int> subset;
        int count;
        Eigen::VectorXd eigenvalues;
    };

    std::vector<int> removeCorrelated(const Eigen::MatrixXf &correlation, double cutoff);
    Result calculateLambda(const Eigen::MatrixXf &genotypes, double cutoff);
}

#endif
