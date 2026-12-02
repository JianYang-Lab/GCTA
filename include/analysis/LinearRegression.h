#pragma once

#include <Eigen/Dense>

#include <vector>

namespace LinearRegression {
Eigen::MatrixXd fit(const std::vector<double>& y, const std::vector<double>& x,
                    std::vector<double>& result, bool table);
}
