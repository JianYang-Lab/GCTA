#pragma once

#include "linalg/ExecutionContext.hpp"

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace pca {
void write(const Eigen::MatrixXd& matrix,
           const std::vector<std::string>& family_ids,
           const std::vector<std::string>& individual_ids,
           const std::vector<int>& keep, const std::string& output_prefix,
           int output_count,
           const gcta_linalg::ExecutionContext& execution_context = gcta_linalg::ExecutionContext{});
}
