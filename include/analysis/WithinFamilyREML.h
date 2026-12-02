#ifndef WITHIN_FAMILY_REML_H
#define WITHIN_FAMILY_REML_H

#include "infra/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <vector>

namespace WithinFamilyREML {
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
              const std::vector<int>& componentIndices, int sampleCount);

template <typename Scalar>
bool invert(const std::vector<int>& componentIndices,
            const Components<Scalar>& components, int sampleCount,
            const Vector<Scalar>& variance, Matrix<Scalar>& inverse, double& logdet);

extern template void sparsify<float>(const std::vector<Matrix<float>>&,
                                     Components<float>&, const std::vector<int>&, int);
extern template void sparsify<double>(const std::vector<Matrix<double>>&,
                                      Components<double>&, const std::vector<int>&, int);
extern template bool invert<float>(const std::vector<int>&,
                                   const Components<float>&, int, const Vector<float>&, Matrix<float>&, double&);
extern template bool invert<double>(const std::vector<int>&,
                                    const Components<double>&, int, const Vector<double>&, Matrix<double>&, double&);
} // namespace WithinFamilyREML

#endif
