#ifndef GRM_PRUNING_H
#define GRM_PRUNING_H

#include <Eigen/Dense>

#include <vector>

namespace GRMPruning {
    void apply(Eigen::MatrixXd &matrix, Eigen::MatrixXf &counts,
               const std::vector<int> &keep, double threshold, bool subset);
}

#endif
