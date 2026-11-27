#ifndef PCA_H
#define PCA_H

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace PCA {
    void write(const Eigen::MatrixXd &matrix,
               const std::vector<std::string> &familyIds,
               const std::vector<std::string> &individualIds,
               const std::vector<int> &keep, const std::string &outputPrefix,
               int outputCount);
}

#endif
