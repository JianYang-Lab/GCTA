#pragma once

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace dense_grm {
struct Output {
    const Eigen::MatrixXd& matrix_;
    const Eigen::MatrixXf& counts_;
    const std::vector<std::string>& family_ids_;
    const std::vector<std::string>& individual_ids_;
    const std::vector<int>& keep_;
};

struct MatrixData {
    Eigen::MatrixXd matrix_;
    Eigen::MatrixXf counts_;
};

MatrixData read(const std::string& input_prefix, int sample_count, bool binary,
                bool skip_counts, bool within_family);
void write(const Output& output, const std::string& output_prefix, bool binary);
} // namespace dense_grm
