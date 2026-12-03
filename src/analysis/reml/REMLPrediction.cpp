#include "infra/numeric_backend.h"

#include "analysis/reml/REMLPrediction.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <fstream>
#include <iomanip>
#include <ostream>
#include <string>
#include <vector>

template <typename Scalar>
REMLPrediction::Matrix<Scalar> REMLPrediction::randomEffects(
    const std::vector<Matrix<Scalar>>& components,
    const std::vector<int>& componentIndices, const Vector<Scalar>& py,
    const Vector<Scalar>& variance) {
    Matrix<Scalar> result(py.size(), static_cast<int>(componentIndices.size()));
    for (int i = 0; i < static_cast<int>(componentIndices.size()); i++) {
        result.col(i) =
            (components[componentIndices[i]] * py) * variance[i];
    }
    return result;
}

template <typename Scalar>
REMLPrediction::Matrix<Scalar> REMLPrediction::randomEffects(
    const Components<Scalar>& components,
    const std::vector<int>& componentIndices, const Vector<Scalar>& py,
    const Vector<Scalar>& variance) {
    Matrix<Scalar> result(py.size(), static_cast<int>(componentIndices.size()));
    for (int i = 0; i < static_cast<int>(componentIndices.size()); i++) {
        result.col(i) =
            (components[componentIndices[i]] * py) * variance[i];
    }
    return result;
}

template <typename Scalar>
REMLPrediction::Vector<Scalar> REMLPrediction::fixedEffects(
    const Matrix<Scalar>& inverseXtVX, const Matrix<Scalar>& inverseVX,
    const Vector<Scalar>& phenotype) {
    return inverseXtVX * (inverseVX.transpose() * phenotype);
}

template <typename Scalar>
REMLPrediction::CrossValidatedBlup<Scalar>
REMLPrediction::crossValidatedBLUP(
    const std::vector<Matrix<Scalar>>& components,
    const std::vector<int>& componentIndices, const Matrix<Scalar>& inverseV,
    const Matrix<Scalar>& inverseVX, const Matrix<Scalar>& inverseXtVX,
    const Matrix<Scalar>& covariates, const Vector<Scalar>& phenotype,
    const Vector<Scalar>& variance) {
    CrossValidatedBlup<Scalar> result;
    Matrix<Scalar> xt = inverseXtVX * inverseVX.transpose();
    result.fixedEffects = xt * phenotype;

    Matrix<Scalar> xProjection = covariates * xt;
    Vector<Scalar> projectionDiagonal = xProjection.diagonal();
    Vector<Scalar> fixedEffectPrediction = xProjection * phenotype;
    Vector<Scalar> leaveOneOutPrediction =
        (fixedEffectPrediction - projectionDiagonal.cwiseProduct(phenotype)).array() /
        (1.0 - projectionDiagonal.array()).array();
    Vector<Scalar> residual = phenotype - leaveOneOutPrediction;
    Vector<Scalar> centeredResidual = residual.array() - residual.mean();
    Vector<Scalar> base = inverseV * centeredResidual;

    const auto componentCount = static_cast<int>(componentIndices.size());
    const auto sampleCount = static_cast<int>(phenotype.size());
    result.bBlups.resize(sampleCount, componentCount);
    result.cvBlups.resize(sampleCount, componentCount);
    for (int i = 0; i < componentCount; i++) {
        result.bBlups.col(i) = base * variance[i];
        Vector<Scalar> blup =
            components[componentIndices[i]] * result.bBlups.col(i);
        Vector<Scalar> diagonal(sampleCount);
        for (int j = 0; j < sampleCount; j++) {
            diagonal[j] = (components[componentIndices[i]].col(j).array() *
                           inverseV.col(j).array())
                              .sum() *
                          variance[i];
        }
        result.cvBlups.col(i) =
            (blup.array() - diagonal.array() * centeredResidual.array()).array() /
            (1.0 - diagonal.array()).array();
    }
    return result;
}

template <typename Scalar>
void REMLPrediction::writeIndividualEffects(
    const std::string& filename, const std::vector<std::string>& fid,
    const std::vector<std::string>& pid, const std::vector<int>& keep,
    const Vector<Scalar>& py, const Vector<Scalar>& variance,
    const Matrix<Scalar>& blupValues) {
    std::ofstream output(filename.c_str());
    for (int i = 0; i < static_cast<int>(keep.size()); i++) {
        output << fid[keep[i]] << "\t" << pid[keep[i]] << "\t";
        for (int j = 0; j < static_cast<int>(variance.size()); j++) {
            output << std::setprecision(6) << py[i] * variance[j] << "\t"
                   << blupValues(i, j) << "\t";
        }
        output << std::endl;
    }
    LOGGER << "\nBLUP solutions of the genetic effects for " << keep.size()
           << " individuals have been saved in the file [" << filename << "]."
           << std::endl;
}

template <typename Scalar>
void REMLPrediction::writeCrossValidatedEffects(
    std::ofstream& output, const std::string& filename,
    const std::vector<std::string>& fid, const std::vector<std::string>& pid,
    const std::vector<int>& keep, const Matrix<Scalar>& bBlups,
    const Matrix<Scalar>& cvBlups) {
    for (int i = 0; i < static_cast<int>(keep.size()); i++) {
        output << fid[keep[i]] << "\t" << pid[keep[i]] << "\t";
        for (int j = 0; j < bBlups.cols(); j++) {
            output << std::setprecision(6) << bBlups(i, j) << "\t"
                   << cvBlups(i, j) << "\t";
        }
        output << std::endl;
    }
    LOGGER << "\ncvBLUP solutions of the genetic effects for " << keep.size()
           << " individuals have been saved in the file [" << filename << "]."
           << std::endl;
}

template REMLPrediction::Matrix<float> REMLPrediction::randomEffects<float>(
    const std::vector<Matrix<float>>&, const std::vector<int>&,
    const Vector<float>&, const Vector<float>&);
template REMLPrediction::Matrix<double> REMLPrediction::randomEffects<double>(
    const std::vector<Matrix<double>>&, const std::vector<int>&,
    const Vector<double>&, const Vector<double>&);

template REMLPrediction::Matrix<float> REMLPrediction::randomEffects<float>(
    const Components<float>&, const std::vector<int>&,
    const Vector<float>&, const Vector<float>&);
template REMLPrediction::Matrix<double> REMLPrediction::randomEffects<double>(
    const Components<double>&, const std::vector<int>&,
    const Vector<double>&, const Vector<double>&);

template REMLPrediction::Vector<float> REMLPrediction::fixedEffects<float>(
    const Matrix<float>&, const Matrix<float>&, const Vector<float>&);
template REMLPrediction::Vector<double> REMLPrediction::fixedEffects<double>(
    const Matrix<double>&, const Matrix<double>&, const Vector<double>&);

template REMLPrediction::CrossValidatedBlup<float>
REMLPrediction::crossValidatedBLUP<float>(
    const std::vector<Matrix<float>>&, const std::vector<int>&,
    const Matrix<float>&, const Matrix<float>&, const Matrix<float>&,
    const Matrix<float>&, const Vector<float>&, const Vector<float>&);
template REMLPrediction::CrossValidatedBlup<double>
REMLPrediction::crossValidatedBLUP<double>(
    const std::vector<Matrix<double>>&, const std::vector<int>&,
    const Matrix<double>&, const Matrix<double>&, const Matrix<double>&,
    const Matrix<double>&, const Vector<double>&, const Vector<double>&);

template void REMLPrediction::writeIndividualEffects<float>(
    const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Vector<float>&, const Vector<float>&, const Matrix<float>&);
template void REMLPrediction::writeIndividualEffects<double>(
    const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Vector<double>&, const Vector<double>&, const Matrix<double>&);

template void REMLPrediction::writeCrossValidatedEffects<float>(
    std::ofstream&, const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Matrix<float>&, const Matrix<float>&);
template void REMLPrediction::writeCrossValidatedEffects<double>(
    std::ofstream&, const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Matrix<double>&, const Matrix<double>&);
