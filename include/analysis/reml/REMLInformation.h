#pragma once

#include "analysis/grm/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <vector>

namespace reml_information {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
template <typename Scalar>
using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
template <typename Scalar>
using Components = SparseComponentVector<Scalar>;

template <typename Scalar>
bool invert(Matrix<Scalar>& matrix, int method);

template <typename Scalar>
void trace_products(const Matrix<Scalar>& projection,
                    const std::vector<Matrix<Scalar>>& components,
                    const std::vector<int>& component_indices,
                    Vector<Scalar>& traces);

template <typename Scalar>
void trace_products(const Matrix<Scalar>& projection,
                    const Components<Scalar>& components,
                    const std::vector<int>& component_indices,
                    Vector<Scalar>& traces);

template <typename Scalar>
void fisher_information(const Matrix<Scalar>& projection,
                        const std::vector<Matrix<Scalar>>& components,
                        const std::vector<int>& component_indices,
                        Matrix<Scalar>& information);

template <typename Scalar>
void fisher_information(const Matrix<Scalar>& projection,
                        const Components<Scalar>& components,
                        const std::vector<int>& component_indices,
                        Matrix<Scalar>& information);

extern template bool invert<float>(Matrix<float>&, int);
extern template bool invert<double>(Matrix<double>&, int);

extern template void trace_products<float>(const Matrix<float>&,
                                           const std::vector<Matrix<float>>&, const std::vector<int>&, Vector<float>&);
extern template void trace_products<double>(const Matrix<double>&,
                                            const std::vector<Matrix<double>>&, const std::vector<int>&, Vector<double>&);

extern template void trace_products<float>(const Matrix<float>&,
                                           const Components<float>&, const std::vector<int>&, Vector<float>&);
extern template void trace_products<double>(const Matrix<double>&,
                                            const Components<double>&, const std::vector<int>&, Vector<double>&);

extern template void fisher_information<float>(const Matrix<float>&,
                                               const std::vector<Matrix<float>>&, const std::vector<int>&, Matrix<float>&);
extern template void fisher_information<double>(const Matrix<double>&,
                                                const std::vector<Matrix<double>>&, const std::vector<int>&, Matrix<double>&);

extern template void fisher_information<float>(const Matrix<float>&,
                                               const Components<float>&, const std::vector<int>&, Matrix<float>&);
extern template void fisher_information<double>(const Matrix<double>&,
                                                const Components<double>&, const std::vector<int>&, Matrix<double>&);
} // namespace reml_information
