#ifndef REML_UPDATES_H
#define REML_UPDATES_H

#include "infra/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <vector>

namespace REMLUpdates {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
template <typename Scalar>
using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
template <typename Scalar>
using Components = SparseComponentVector<Scalar>;

template <typename Scalar>
void expectationMaximization(const Matrix<Scalar>& projection,
                             const Vector<Scalar>& phenotype,
                             const std::vector<Matrix<Scalar>>& components,
                             const std::vector<int>& componentIndices,
                             const Vector<Scalar>& previousVariance,
                             int sampleCount,
                             Vector<Scalar>& Py,
                             Vector<Scalar>& updated);

template <typename Scalar>
void expectationMaximization(const Matrix<Scalar>& projection,
                             const Vector<Scalar>& phenotype,
                             const Components<Scalar>& components,
                             const std::vector<int>& componentIndices,
                             const Vector<Scalar>& previousVariance,
                             int sampleCount,
                             Vector<Scalar>& Py,
                             Vector<Scalar>& updated);

template <typename Scalar>
bool averageInformation(const Matrix<Scalar>& projection,
                        const Vector<Scalar>& phenotype,
                        const std::vector<Matrix<Scalar>>& components,
                        const std::vector<int>& componentIndices,
                        const Vector<Scalar>& previousVariance,
                        double dlogL,
                        int inverseMethod,
                        Matrix<Scalar>& Hi,
                        Vector<Scalar>& Py,
                        Vector<Scalar>& updated);

template <typename Scalar>
bool averageInformation(const Matrix<Scalar>& projection,
                        const Vector<Scalar>& phenotype,
                        const Components<Scalar>& components,
                        const std::vector<int>& componentIndices,
                        const Vector<Scalar>& previousVariance,
                        double dlogL,
                        int inverseMethod,
                        Matrix<Scalar>& Hi,
                        Vector<Scalar>& Py,
                        Vector<Scalar>& updated);

template <typename Scalar>
void fisherScoring(const Matrix<Scalar>& projection,
                   const Vector<Scalar>& phenotype,
                   const std::vector<Matrix<Scalar>>& components,
                   const std::vector<int>& componentIndices,
                   const Matrix<Scalar>& inverseInformation,
                   Vector<Scalar>& Py,
                   Vector<Scalar>& updated);

template <typename Scalar>
void fisherScoring(const Matrix<Scalar>& projection,
                   const Vector<Scalar>& phenotype,
                   const Components<Scalar>& components,
                   const std::vector<int>& componentIndices,
                   const Matrix<Scalar>& inverseInformation,
                   Vector<Scalar>& Py,
                   Vector<Scalar>& updated);

extern template void expectationMaximization<float>(const Matrix<float>&,
                                                    const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                                    const Vector<float>&, int, Vector<float>&, Vector<float>&);
extern template void expectationMaximization<double>(const Matrix<double>&,
                                                     const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                                     const Vector<double>&, int, Vector<double>&, Vector<double>&);

extern template void expectationMaximization<float>(const Matrix<float>&,
                                                    const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                                    const Vector<float>&, int, Vector<float>&, Vector<float>&);
extern template void expectationMaximization<double>(const Matrix<double>&,
                                                     const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                                     const Vector<double>&, int, Vector<double>&, Vector<double>&);

extern template bool averageInformation<float>(const Matrix<float>&,
                                               const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                               const Vector<float>&, double, int, Matrix<float>&, Vector<float>&, Vector<float>&);
extern template bool averageInformation<double>(const Matrix<double>&,
                                                const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                                const Vector<double>&, double, int, Matrix<double>&, Vector<double>&, Vector<double>&);

extern template bool averageInformation<float>(const Matrix<float>&,
                                               const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                               const Vector<float>&, double, int, Matrix<float>&, Vector<float>&, Vector<float>&);
extern template bool averageInformation<double>(const Matrix<double>&,
                                                const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                                const Vector<double>&, double, int, Matrix<double>&, Vector<double>&, Vector<double>&);

extern template void fisherScoring<float>(const Matrix<float>&,
                                          const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                          const Matrix<float>&, Vector<float>&, Vector<float>&);
extern template void fisherScoring<double>(const Matrix<double>&,
                                           const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                           const Matrix<double>&, Vector<double>&, Vector<double>&);

extern template void fisherScoring<float>(const Matrix<float>&,
                                          const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                          const Matrix<float>&, Vector<float>&, Vector<float>&);
extern template void fisherScoring<double>(const Matrix<double>&,
                                           const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                           const Matrix<double>&, Vector<double>&, Vector<double>&);
} // namespace REMLUpdates

#endif
