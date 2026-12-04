#pragma once

#include "analysis/grm/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <vector>

namespace reml_updates {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
template <typename Scalar>
using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
template <typename Scalar>
using Components = SparseComponentVector<Scalar>;

template <typename Scalar>
void expectation_maximization(const Matrix<Scalar>& projection,
                              const Vector<Scalar>& phenotype,
                              const std::vector<Matrix<Scalar>>& components,
                              const std::vector<int>& component_indices,
                              const Vector<Scalar>& previous_variance,
                              int sample_count,
                              Vector<Scalar>& py,
                              Vector<Scalar>& updated);

template <typename Scalar>
void expectation_maximization(const Matrix<Scalar>& projection,
                              const Vector<Scalar>& phenotype,
                              const Components<Scalar>& components,
                              const std::vector<int>& component_indices,
                              const Vector<Scalar>& previous_variance,
                              int sample_count,
                              Vector<Scalar>& py,
                              Vector<Scalar>& updated);

template <typename Scalar>
bool average_information(const Matrix<Scalar>& projection,
                         const Vector<Scalar>& phenotype,
                         const std::vector<Matrix<Scalar>>& components,
                         const std::vector<int>& component_indices,
                         const Vector<Scalar>& previous_variance,
                         double dlog_l,
                         int inverse_method,
                         Matrix<Scalar>& hi,
                         Vector<Scalar>& py,
                         Vector<Scalar>& updated);

template <typename Scalar>
bool average_information(const Matrix<Scalar>& projection,
                         const Vector<Scalar>& phenotype,
                         const Components<Scalar>& components,
                         const std::vector<int>& component_indices,
                         const Vector<Scalar>& previous_variance,
                         double dlog_l,
                         int inverse_method,
                         Matrix<Scalar>& hi,
                         Vector<Scalar>& py,
                         Vector<Scalar>& updated);

template <typename Scalar>
void fisher_scoring(const Matrix<Scalar>& projection,
                    const Vector<Scalar>& phenotype,
                    const std::vector<Matrix<Scalar>>& components,
                    const std::vector<int>& component_indices,
                    const Matrix<Scalar>& inverse_information,
                    Vector<Scalar>& py,
                    Vector<Scalar>& updated);

template <typename Scalar>
void fisher_scoring(const Matrix<Scalar>& projection,
                    const Vector<Scalar>& phenotype,
                    const Components<Scalar>& components,
                    const std::vector<int>& component_indices,
                    const Matrix<Scalar>& inverse_information,
                    Vector<Scalar>& py,
                    Vector<Scalar>& updated);

extern template void expectation_maximization<float>(const Matrix<float>&,
                                                     const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                                     const Vector<float>&, int, Vector<float>&, Vector<float>&);
extern template void expectation_maximization<double>(const Matrix<double>&,
                                                      const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                                      const Vector<double>&, int, Vector<double>&, Vector<double>&);

extern template void expectation_maximization<float>(const Matrix<float>&,
                                                     const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                                     const Vector<float>&, int, Vector<float>&, Vector<float>&);
extern template void expectation_maximization<double>(const Matrix<double>&,
                                                      const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                                      const Vector<double>&, int, Vector<double>&, Vector<double>&);

extern template bool average_information<float>(const Matrix<float>&,
                                                const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                                const Vector<float>&, double, int, Matrix<float>&, Vector<float>&, Vector<float>&);
extern template bool average_information<double>(const Matrix<double>&,
                                                 const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                                 const Vector<double>&, double, int, Matrix<double>&, Vector<double>&, Vector<double>&);

extern template bool average_information<float>(const Matrix<float>&,
                                                const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                                const Vector<float>&, double, int, Matrix<float>&, Vector<float>&, Vector<float>&);
extern template bool average_information<double>(const Matrix<double>&,
                                                 const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                                 const Vector<double>&, double, int, Matrix<double>&, Vector<double>&, Vector<double>&);

extern template void fisher_scoring<float>(const Matrix<float>&,
                                           const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                           const Matrix<float>&, Vector<float>&, Vector<float>&);
extern template void fisher_scoring<double>(const Matrix<double>&,
                                            const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                            const Matrix<double>&, Vector<double>&, Vector<double>&);

extern template void fisher_scoring<float>(const Matrix<float>&,
                                           const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                           const Matrix<float>&, Vector<float>&, Vector<float>&);
extern template void fisher_scoring<double>(const Matrix<double>&,
                                            const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                            const Matrix<double>&, Vector<double>&, Vector<double>&);
} // namespace reml_updates
