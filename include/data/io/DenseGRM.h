#ifndef DENSE_GRM_H
#define DENSE_GRM_H

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace DenseGRM {
    struct Output {
        const Eigen::MatrixXd &matrix;
        const Eigen::MatrixXf &counts;
        const std::vector<std::string> &familyIds;
        const std::vector<std::string> &individualIds;
        const std::vector<int> &keep;
    };

    void write(const Output &output, const std::string &outputPrefix, bool binary);
}

#endif
