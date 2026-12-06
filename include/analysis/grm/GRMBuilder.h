#pragma once

#include <Eigen/Dense>

#include "linalg/ExecutionContext.hpp"

#include <string>
#include <vector>

namespace grm_builder {
struct Input {
    Eigen::MatrixXf& genotypes_;
    Eigen::MatrixXd& matrix_;
    Eigen::MatrixXf& counts_;
    const std::vector<int>& include_;
    const std::vector<int>& keep_;
    const std::vector<double>& mu_;
    Eigen::VectorXd& marker_sd_;
    bool dominance_;
    bool x_chromosome_;
    bool inbred_;
    bool output_binary_;
    int method_;
    bool mlma_;
    bool f3_;
    bool have_missing_;
    bool dosage_;
    const std::vector<std::string>& family_ids_;
    const std::vector<std::string>& individual_ids_;
    const std::string& output_prefix_;
};

void build(const gcta_linalg::ExecutionContext& context, Input& input);
} // namespace grm_builder
