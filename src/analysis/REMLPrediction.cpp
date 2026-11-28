#include "infra/cpu.h"

#include "analysis/REMLPrediction.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <vector>

template<typename Scalar>
REMLPrediction::Matrix<Scalar> REMLPrediction::randomEffects(
    const std::vector<Matrix<Scalar>> &components,
    const std::vector<int> &componentIndices, const Vector<Scalar> &py,
    const Vector<Scalar> &variance) {
    Matrix<Scalar> result(py.size(), static_cast<int>(componentIndices.size()));
    for(int i = 0; i < static_cast<int>(componentIndices.size()); i++) {
        result.col(i) =
            (components[componentIndices[i]] * py) * variance[i];
    }
    return result;
}

template<typename Scalar>
REMLPrediction::Matrix<Scalar> REMLPrediction::randomEffects(
    const std::vector<Sparse<Scalar>> &components,
    const std::vector<int> &componentIndices, const Vector<Scalar> &py,
    const Vector<Scalar> &variance) {
    Matrix<Scalar> result(py.size(), static_cast<int>(componentIndices.size()));
    for(int i = 0; i < static_cast<int>(componentIndices.size()); i++) {
        result.col(i) =
            (components[componentIndices[i]] * py) * variance[i];
    }
    return result;
}

template<typename Scalar>
REMLPrediction::Vector<Scalar> REMLPrediction::fixedEffects(
    const Matrix<Scalar> &inverseXtVX, const Matrix<Scalar> &inverseVX,
    const Vector<Scalar> &phenotype) {
    return inverseXtVX * (inverseVX.transpose() * phenotype);
}

template<typename Scalar>
REMLPrediction::CrossValidatedBlup<Scalar>
REMLPrediction::crossValidatedBLUP(
    const std::vector<Matrix<Scalar>> &components,
    const std::vector<int> &componentIndices, const Matrix<Scalar> &inverseV,
    const Matrix<Scalar> &inverseVX, const Matrix<Scalar> &inverseXtVX,
    const Matrix<Scalar> &covariates, const Vector<Scalar> &phenotype,
    const Vector<Scalar> &variance) {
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

    const int componentCount = static_cast<int>(componentIndices.size());
    const int sampleCount = static_cast<int>(phenotype.size());
    result.bBlups.resize(sampleCount, componentCount);
    result.cvBlups.resize(sampleCount, componentCount);
    for(int i = 0; i < componentCount; i++) {
        result.bBlups.col(i) = base * variance[i];
        Vector<Scalar> blup =
            components[componentIndices[i]] * result.bBlups.col(i);
        Vector<Scalar> diagonal(sampleCount);
        for(int j = 0; j < sampleCount; j++) {
            diagonal[j] = (components[componentIndices[i]].col(j).array() *
                inverseV.col(j).array()).sum() * variance[i];
        }
        result.cvBlups.col(i) =
            (blup.array() - diagonal.array() * centeredResidual.array()).array() /
            (1.0 - diagonal.array()).array();
    }
    return result;
}

template REMLPrediction::Matrix<float> REMLPrediction::randomEffects<float>(
    const std::vector<Matrix<float>> &, const std::vector<int> &,
    const Vector<float> &, const Vector<float> &);
template REMLPrediction::Matrix<double> REMLPrediction::randomEffects<double>(
    const std::vector<Matrix<double>> &, const std::vector<int> &,
    const Vector<double> &, const Vector<double> &);

template REMLPrediction::Matrix<float> REMLPrediction::randomEffects<float>(
    const std::vector<Sparse<float>> &, const std::vector<int> &,
    const Vector<float> &, const Vector<float> &);
template REMLPrediction::Matrix<double> REMLPrediction::randomEffects<double>(
    const std::vector<Sparse<double>> &, const std::vector<int> &,
    const Vector<double> &, const Vector<double> &);

template REMLPrediction::Vector<float> REMLPrediction::fixedEffects<float>(
    const Matrix<float> &, const Matrix<float> &, const Vector<float> &);
template REMLPrediction::Vector<double> REMLPrediction::fixedEffects<double>(
    const Matrix<double> &, const Matrix<double> &, const Vector<double> &);

template REMLPrediction::CrossValidatedBlup<float>
REMLPrediction::crossValidatedBLUP<float>(
    const std::vector<Matrix<float>> &, const std::vector<int> &,
    const Matrix<float> &, const Matrix<float> &, const Matrix<float> &,
    const Matrix<float> &, const Vector<float> &, const Vector<float> &);
template REMLPrediction::CrossValidatedBlup<double>
REMLPrediction::crossValidatedBLUP<double>(
    const std::vector<Matrix<double>> &, const std::vector<int> &,
    const Matrix<double> &, const Matrix<double> &, const Matrix<double> &,
    const Matrix<double> &, const Vector<double> &, const Vector<double> &);
