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
// Prunes a binary GRM in one streaming pass: the whole-matrix path held an
// N x N double matrix and paid a stream call per value. keep must hold the
// input rows in ascending order; the written bytes equal read + apply + write.
void prune_binary(const std::string& input_prefix, const std::string& output_prefix,
                  const std::vector<std::string>& family_ids, const std::vector<std::string>& individual_ids,
                  const std::vector<int>& keep, double threshold);
} // namespace dense_grm
