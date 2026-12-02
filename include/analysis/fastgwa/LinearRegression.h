#pragma once

#include <Eigen/Dense>

#include <vector>

namespace LinearRegression {
Eigen::MatrixXd fit(const std::vector<double>& phenotypes, const std::vector<double>& predictor,
                    std::vector<double>& result, bool table);
}
