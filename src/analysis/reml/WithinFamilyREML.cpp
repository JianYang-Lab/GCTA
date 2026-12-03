#include "infra/numeric_backend.h"

#include "analysis/reml/WithinFamilyREML.h"

#include "infra/Logger.h"

#include <Eigen/Dense>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>

#include <cmath>
#include <ostream>
#include <vector>

template <typename Scalar>
void WithinFamilyREML::sparsify(const std::vector<Matrix<Scalar>>& dense,
                                Components<Scalar>& sparse,
                                const std::vector<int>& componentIndices, int sampleCount) {
    LOGGER << "Accelarating for family based GRM ..." << std::endl;
    sparse.resize(componentIndices.size());
    const int numComponents = static_cast<int>(componentIndices.size());
    for (int pos = 0; pos < numComponents - 1; pos++) {
        sparse[pos] = dense[pos].sparseView();
    }
    const int pos = componentIndices.back();
    sparse[pos].resize(sampleCount, sampleCount);
    sparse[pos].setIdentity();
}

template <typename Scalar>
bool WithinFamilyREML::invert(const std::vector<int>& componentIndices,
                              const Components<Scalar>& components, int sampleCount,
                              const Vector<Scalar>& variance, Matrix<Scalar>& inverse, double& logdet) {
    if (componentIndices.size() == 1) {
        inverse = Matrix<Scalar>::Zero(sampleCount, sampleCount);
        inverse.diagonal() = Vector<Scalar>::Constant(sampleCount, 1.0 / variance[0]);
        logdet = sampleCount * std::log(variance[0]);
        return true;
    }

    Sparse<Scalar> total(sampleCount, sampleCount);
    for (std::size_t i = 0; i < componentIndices.size(); i++) {
        total = total + components[componentIndices[i]] * variance[i];
    }
    Eigen::SimplicialLDLT<Sparse<Scalar>> solver;
    solver.compute(total);
    if (solver.info() != Eigen::Success) LOGGER.e(0, "can't invert the within-family relatedness matrix");

    logdet = solver.vectorD().array().log().sum();
    const Sparse<Scalar> inverseSparse = solver.solve(components[componentIndices.back()]);
    inverse = Matrix<Scalar>(inverseSparse);
    return true;
}

template void WithinFamilyREML::sparsify<float>(const std::vector<Matrix<float>>&,
                                                Components<float>&, const std::vector<int>&, int);
template void WithinFamilyREML::sparsify<double>(const std::vector<Matrix<double>>&,
                                                 Components<double>&, const std::vector<int>&, int);
template bool WithinFamilyREML::invert<float>(const std::vector<int>&,
                                              const Components<float>&, int, const Vector<float>&, Matrix<float>&, double&);
template bool WithinFamilyREML::invert<double>(const std::vector<int>&,
                                               const Components<double>&, int, const Vector<double>&, Matrix<double>&, double&);
