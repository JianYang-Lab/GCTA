#pragma once

#include <Eigen/Dense>

#include <vector>

namespace grm_pruning {
void apply(Eigen::MatrixXd& matrix, Eigen::MatrixXf& counts,
           const std::vector<int>& keep, double threshold, bool subset);
}
