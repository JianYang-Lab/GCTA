#pragma once

#include "analysis/grm/DenseGRM.h"

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace grm_alignment {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

struct Source {
    std::string prefix_;
    std::vector<std::string> ids_;
    dense_grm::MatrixData data_;
};

void align(const std::string& grm_list_file, bool binary);

std::vector<dense_grm::MatrixData> write(
    const std::vector<Source>& sources,
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids,
    const std::vector<int>& keep);

template <typename Scalar>
Matrix<Scalar> copy_matrix(const Matrix<Scalar>& source, const std::vector<int>& kp);

template <typename Scalar>
Matrix<Scalar> align_matrix(const Matrix<Scalar>& source, const std::vector<int>& kp);

extern template Matrix<float> copy_matrix<float>(const Matrix<float>&, const std::vector<int>&);
extern template Matrix<double> copy_matrix<double>(const Matrix<double>&, const std::vector<int>&);
extern template Matrix<float> align_matrix<float>(const Matrix<float>&, const std::vector<int>&);
extern template Matrix<double> align_matrix<double>(const Matrix<double>&, const std::vector<int>&);
} // namespace grm_alignment
