#pragma once

#include <Eigen/Dense>

namespace MatrixOperations {

bool inverse_llt(Eigen::MatrixXd& matrix, double& logdet);

}
