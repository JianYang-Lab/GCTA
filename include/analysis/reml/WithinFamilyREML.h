#pragma once

#include "analysis/grm/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <vector>

namespace within_family_reml {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
template <typename Scalar>
using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
template <typename Scalar>
using Components = SparseComponentVector<Scalar>;

template <typename Scalar>
void sparsify(const std::vector<Matrix<Scalar>>& dense, Components<Scalar>& sparse,
              const std::vector<int>& component_indices, int sample_count);

template <typename Scalar>
bool invert(const std::vector<int>& component_indices,
            const Components<Scalar>& components, int sample_count,
            const Vector<Scalar>& variance, Matrix<Scalar>& inverse, double& logdet);

extern template void sparsify<float>(const std::vector<Matrix<float>>&,
                                     Components<float>&, const std::vector<int>&, int);
extern template void sparsify<double>(const std::vector<Matrix<double>>&,
                                      Components<double>&, const std::vector<int>&, int);
extern template bool invert<float>(const std::vector<int>&,
                                   const Components<float>&, int, const Vector<float>&, Matrix<float>&, double&);
extern template bool invert<double>(const std::vector<int>&,
                                    const Components<double>&, int, const Vector<double>&, Matrix<double>&, double&);
} // namespace within_family_reml
