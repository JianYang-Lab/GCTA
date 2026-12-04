#pragma once

#include <Eigen/Dense>

#include <vector>

namespace reml_bending {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

template <typename Scalar>
bool bend_eigenvalues(Vector<Scalar>& eval, double diagonal_scale);

template <typename Scalar>
void bend_components(std::vector<Matrix<Scalar>>& components,
                     const std::vector<int>& component_indices,
                     double diagonal_scale, Matrix<Scalar>& inverse_v,
                     Matrix<Scalar>& projection);

extern template bool bend_eigenvalues<float>(Vector<float>&, double);
extern template bool bend_eigenvalues<double>(Vector<double>&, double);
extern template void bend_components<float>(
    std::vector<Matrix<float>>&, const std::vector<int>&, double,
    Matrix<float>&, Matrix<float>&);
extern template void bend_components<double>(
    std::vector<Matrix<double>>&, const std::vector<int>&, double,
    Matrix<double>&, Matrix<double>&);
} // namespace reml_bending
