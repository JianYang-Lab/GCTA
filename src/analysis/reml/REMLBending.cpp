#include "analysis/reml/REMLBending.h"

#include "infra/Logger.h"
#include "infra/symmetric_eigen.h"

#include <Eigen/Dense>

#include <cstddef>
#include <ostream>
#include <type_traits>
#include <vector>

template <typename Scalar>
bool reml_bending::bend_eigenvalues(Vector<Scalar>& eval, double diagonal_scale) {
    Eigen::Index j = 0;
    double eval_m = eval.mean();
    if (eval.minCoeff() > 1e-6) return false;
    double negative_sum = 0.0, last_negative = 0.0;
    for (j = 0; j < eval.size(); j++) {
        if (eval[j] >= 0) continue;
        negative_sum += eval[j];
        last_negative = -eval[j];
    }
    double bend_weight = negative_sum * negative_sum / diagonal_scale + 1;
    for (j = 0; j < eval.size(); j++) {
        if (eval[j] >= 0) continue;
        eval[j] = last_negative * (negative_sum - eval[j]) * (negative_sum - eval[j]) / bend_weight;
    }
    eval *= eval_m / eval.mean();
    return true;
}

template <typename Scalar>
void reml_bending::bend_components(std::vector<Matrix<Scalar>>& components,
                                   const std::vector<int>& component_indices,
                                   double diagonal_scale, Matrix<Scalar>& inverse_v,
                                   Matrix<Scalar>& projection) {
    inverse_v.resize(0, 0);
    projection.resize(0, 0);
    LOGGER << "Bending the GRM(s) to be positive-definite (may take a while if there are multiple GRMs)..." << std::endl;
    for (std::size_t i = 0; i + 1 < component_indices.size(); i++) {
        if constexpr (std::is_same<Scalar, double>::value) {
            const infra::SymmetricEigen eigensolver = infra::symmetric_eigen(components[component_indices[i]]);
            Vector<Scalar> eval = eigensolver.eigenvalues_;
            if (bend_eigenvalues(eval, diagonal_scale)) {
                components[component_indices[i]] =
                    eigensolver.eigenvectors_ * Eigen::DiagonalMatrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>(eval) *
                    eigensolver.eigenvectors_.transpose();
                LOGGER << "Bending the " << i + 1 << "th GRM completed." << std::endl;
            }
        } else {
            const infra::SymmetricEigenFloat eigensolver =
                infra::symmetric_eigen_float(components[component_indices[i]]);
            Vector<Scalar> eval = eigensolver.eigenvalues_;
            if (bend_eigenvalues(eval, diagonal_scale)) {
                components[component_indices[i]] =
                    eigensolver.eigenvectors_ * Eigen::DiagonalMatrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>(eval) *
                    eigensolver.eigenvectors_.transpose();
                LOGGER << "Bending the " << i + 1 << "th GRM completed." << std::endl;
            }
        }
    }
}

template bool reml_bending::bend_eigenvalues<float>(Vector<float>&, double);
template bool reml_bending::bend_eigenvalues<double>(Vector<double>&, double);
template void reml_bending::bend_components<float>(
    std::vector<Matrix<float>>&, const std::vector<int>&, double,
    Matrix<float>&, Matrix<float>&);
template void reml_bending::bend_components<double>(
    std::vector<Matrix<double>>&, const std::vector<int>&, double,
    Matrix<double>&, Matrix<double>&);
