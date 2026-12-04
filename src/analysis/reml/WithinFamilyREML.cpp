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
void within_family_reml::sparsify(const std::vector<Matrix<Scalar>>& dense,
                                  Components<Scalar>& sparse,
                                  const std::vector<int>& component_indices, int sample_count) {
    LOGGER << "Accelarating for family based GRM ..." << std::endl;
    sparse.resize(component_indices.size());
    const int num_components = static_cast<int>(component_indices.size());
    for (int pos = 0; pos < num_components - 1; pos++) {
        sparse[pos] = dense[pos].sparseView();
    }
    const int pos = component_indices.back();
    sparse[pos].resize(sample_count, sample_count);
    sparse[pos].setIdentity();
}

template <typename Scalar>
bool within_family_reml::invert(const std::vector<int>& component_indices,
                                const Components<Scalar>& components, int sample_count,
                                const Vector<Scalar>& variance, Matrix<Scalar>& inverse, double& logdet) {
    if (component_indices.size() == 1) {
        inverse = Matrix<Scalar>::Zero(sample_count, sample_count);
        inverse.diagonal() = Vector<Scalar>::Constant(sample_count, 1.0 / variance[0]);
        logdet = sample_count * std::log(variance[0]);
        return true;
    }

    Sparse<Scalar> total(sample_count, sample_count);
    for (std::size_t i = 0; i < component_indices.size(); i++) {
        total = total + components[component_indices[i]] * variance[i];
    }
    Eigen::SimplicialLDLT<Sparse<Scalar>> solver;
    solver.compute(total);
    if (solver.info() != Eigen::Success) LOGGER.e(0, "can't invert the within-family relatedness matrix");

    logdet = solver.vectorD().array().log().sum();
    const Sparse<Scalar> inverse_sparse = solver.solve(components[component_indices.back()]);
    inverse = Matrix<Scalar>(inverse_sparse);
    return true;
}

template void within_family_reml::sparsify<float>(const std::vector<Matrix<float>>&,
                                                  Components<float>&, const std::vector<int>&, int);
template void within_family_reml::sparsify<double>(const std::vector<Matrix<double>>&,
                                                   Components<double>&, const std::vector<int>&, int);
template bool within_family_reml::invert<float>(const std::vector<int>&,
                                                const Components<float>&, int, const Vector<float>&, Matrix<float>&, double&);
template bool within_family_reml::invert<double>(const std::vector<int>&,
                                                 const Components<double>&, int, const Vector<double>&, Matrix<double>&, double&);
