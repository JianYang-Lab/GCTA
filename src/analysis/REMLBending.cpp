// The MKL backend must be selected before any Eigen header: the explicitly
// instantiated float templates below otherwise provide a non-MKL copy of shared
// Eigen symbols to the whole binary.
#include "infra/cpu.h"

#include "analysis/REMLBending.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cstddef>
#include <vector>

template<typename Scalar>
bool REMLBending::bendEigenvalues(Vector<Scalar> &eval, double diagonalScale) {
    int j = 0;
    double eval_m = eval.mean();
    if (eval.minCoeff() > 1e-6) return false;
    double S = 0.0, P = 0.0;
    for (j = 0; j < eval.size(); j++) {
        if (eval[j] >= 0) continue;
        S += eval[j];
        P = -eval[j];
    }
    double W = S * S / diagonalScale + 1;
    for (j = 0; j < eval.size(); j++) {
        if (eval[j] >= 0) continue;
        eval[j] = P * (S - eval[j])*(S - eval[j]) / W;
    }
    eval *= eval_m / eval.mean();
    return true;
}

template<typename Scalar>
void REMLBending::bendComponents(std::vector<Matrix<Scalar>> &components,
                                 const std::vector<int> &componentIndices,
                                 double diagonalScale, Matrix<Scalar> &inverseV,
                                 Matrix<Scalar> &projection) {
    inverseV.resize(0, 0);
    projection.resize(0, 0);
    LOGGER << "Bending the GRM(s) to be positive-definite (may take a while if there are multiple GRMs)..." << endl;
    for (std::size_t i = 0; i + 1 < componentIndices.size(); i++) {
        Eigen::SelfAdjointEigenSolver<Matrix<Scalar>> eigensolver(
            components[componentIndices[i]]);
        Vector<Scalar> eval = eigensolver.eigenvalues();
        if (bendEigenvalues(eval, diagonalScale)) {
            components[componentIndices[i]] = eigensolver.eigenvectors()
                * Eigen::DiagonalMatrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>(eval)
                * eigensolver.eigenvectors().transpose();
            LOGGER << "Bending the " << i + 1 << "th GRM completed." << endl;
        }
    }
}

template bool REMLBending::bendEigenvalues<float>(Vector<float> &, double);
template bool REMLBending::bendEigenvalues<double>(Vector<double> &, double);
template void REMLBending::bendComponents<float>(
    std::vector<Matrix<float>> &, const std::vector<int> &, double,
    Matrix<float> &, Matrix<float> &);
template void REMLBending::bendComponents<double>(
    std::vector<Matrix<double>> &, const std::vector<int> &, double,
    Matrix<double> &, Matrix<double> &);
