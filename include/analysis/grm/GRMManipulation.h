#pragma once

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace grm_manipulation {
std::vector<std::string> correlated_samples(
    const Eigen::MatrixXd& matrix, const std::vector<int>& keep,
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids, double cutoff);
void subset(Eigen::MatrixXd& matrix, const std::vector<int>& keep);
void subset(Eigen::MatrixXf& matrix, const std::vector<int>& keep);
void adjust(Eigen::MatrixXd& matrix, const Eigen::MatrixXf& counts,
            const std::vector<int>& keep, double factor);
void dosage_compensate(Eigen::MatrixXd& matrix, const std::vector<int>& keep,
                       const std::vector<int>& sex, int mode);
} // namespace grm_manipulation
