#include "analysis/reml/REMLBending.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cstddef>
#include <ostream>
#include <vector>

template <typename Scalar>
bool REMLBending::bendEigenvalues(Vector<Scalar>& eval, double diagonalScale) {
    Eigen::Index j = 0;
    double eval_m = eval.mean();
    if (eval.minCoeff() > 1e-6) return false;
    double negativeSum = 0.0, lastNegative = 0.0;
    for (j = 0; j < eval.size(); j++) {
        if (eval[j] >= 0) continue;
        negativeSum += eval[j];
        lastNegative = -eval[j];
    }
    double bendWeight = negativeSum * negativeSum / diagonalScale + 1;
    for (j = 0; j < eval.size(); j++) {
        if (eval[j] >= 0) continue;
        eval[j] = lastNegative * (negativeSum - eval[j]) * (negativeSum - eval[j]) / bendWeight;
    }
    eval *= eval_m / eval.mean();
    return true;
}

template <typename Scalar>
void REMLBending::bendComponents(std::vector<Matrix<Scalar>>& components,
                                 const std::vector<int>& componentIndices,
                                 double diagonalScale, Matrix<Scalar>& inverseV,
                                 Matrix<Scalar>& projection) {
    inverseV.resize(0, 0);
    projection.resize(0, 0);
    LOGGER << "Bending the GRM(s) to be positive-definite (may take a while if there are multiple GRMs)..." << std::endl;
    for (std::size_t i = 0; i + 1 < componentIndices.size(); i++) {
        Eigen::SelfAdjointEigenSolver<Matrix<Scalar>> eigensolver(
            components[componentIndices[i]]);
        Vector<Scalar> eval = eigensolver.eigenvalues();
        if (bendEigenvalues(eval, diagonalScale)) {
            components[componentIndices[i]] = eigensolver.eigenvectors() * Eigen::DiagonalMatrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>(eval) * eigensolver.eigenvectors().transpose();
            LOGGER << "Bending the " << i + 1 << "th GRM completed." << std::endl;
        }
    }
}

template bool REMLBending::bendEigenvalues<float>(Vector<float>&, double);
template bool REMLBending::bendEigenvalues<double>(Vector<double>&, double);
template void REMLBending::bendComponents<float>(
    std::vector<Matrix<float>>&, const std::vector<int>&, double,
    Matrix<float>&, Matrix<float>&);
template void REMLBending::bendComponents<double>(
    std::vector<Matrix<double>>&, const std::vector<int>&, double,
    Matrix<double>&, Matrix<double>&);
