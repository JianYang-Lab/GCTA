#ifndef REML_PREDICTION_H
#define REML_PREDICTION_H

#include "infra/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <fstream>
#include <string>
#include <vector>

namespace REMLPrediction {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    template<typename Scalar>
    using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
    template<typename Scalar>
    using Components = SparseComponentVector<Scalar>;

    // BLUP of each selected random effect: column i is
    // (component[componentIndices[i]] * py) * variance[i].
    template<typename Scalar>
    Matrix<Scalar> randomEffects(const std::vector<Matrix<Scalar>> &components,
                                 const std::vector<int> &componentIndices,
                                 const Vector<Scalar> &py,
                                 const Vector<Scalar> &variance);

    template<typename Scalar>
    Matrix<Scalar> randomEffects(const Components<Scalar> &components,
                                 const std::vector<int> &componentIndices,
                                 const Vector<Scalar> &py,
                                 const Vector<Scalar> &variance);

    // Fixed-effect estimates: inverseXtVX * (inverseVX.transpose() * phenotype).
    template<typename Scalar>
    Vector<Scalar> fixedEffects(const Matrix<Scalar> &inverseXtVX,
                                const Matrix<Scalar> &inverseVX,
                                const Vector<Scalar> &phenotype);

    template<typename Scalar>
    struct CrossValidatedBlup {
        Vector<Scalar> fixedEffects;
        Matrix<Scalar> bBlups;
        Matrix<Scalar> cvBlups;
    };

    // Leave-one-out predictions from the dense genetic relationship matrices.
    // The design matrices must come from the same variance components as the
    // component list; the caller recomputes them after the fit.
    template<typename Scalar>
    CrossValidatedBlup<Scalar> crossValidatedBLUP(
        const std::vector<Matrix<Scalar>> &components,
        const std::vector<int> &componentIndices,
        const Matrix<Scalar> &inverseV,
        const Matrix<Scalar> &inverseVX,
        const Matrix<Scalar> &inverseXtVX,
        const Matrix<Scalar> &covariates,
        const Vector<Scalar> &phenotype,
        const Vector<Scalar> &variance);

    // Writes the legacy .indi.blp layout: a headerless row per kept individual
    // with both the BLUP, scaled by the individual's own py value, and the
    // corresponding u entry for every variance component.
    template<typename Scalar>
    void writeIndividualEffects(const std::string &filename,
                                const std::vector<std::string> &fid,
                                const std::vector<std::string> &pid,
                                const std::vector<int> &keep,
                                const Vector<Scalar> &py,
                                const Vector<Scalar> &variance,
                                const Matrix<Scalar> &u);

    // Writes the legacy .indi.cvblp layout: a headerless row per kept
    // individual with both cross-validated BLUPs for every component.
    template<typename Scalar>
    void writeCrossValidatedEffects(std::ofstream &output,
                                    const std::string &filename,
                                    const std::vector<std::string> &fid,
                                    const std::vector<std::string> &pid,
                                    const std::vector<int> &keep,
                                    const Matrix<Scalar> &bBlups,
                                    const Matrix<Scalar> &cvBlups);

    extern template Matrix<float> randomEffects<float>(
        const std::vector<Matrix<float>> &, const std::vector<int> &,
        const Vector<float> &, const Vector<float> &);
    extern template Matrix<double> randomEffects<double>(
        const std::vector<Matrix<double>> &, const std::vector<int> &,
        const Vector<double> &, const Vector<double> &);

    extern template Matrix<float> randomEffects<float>(
        const Components<float> &, const std::vector<int> &,
        const Vector<float> &, const Vector<float> &);
    extern template Matrix<double> randomEffects<double>(
        const Components<double> &, const std::vector<int> &,
        const Vector<double> &, const Vector<double> &);

    extern template Vector<float> fixedEffects<float>(
        const Matrix<float> &, const Matrix<float> &, const Vector<float> &);
    extern template Vector<double> fixedEffects<double>(
        const Matrix<double> &, const Matrix<double> &, const Vector<double> &);

    extern template CrossValidatedBlup<float> crossValidatedBLUP<float>(
        const std::vector<Matrix<float>> &, const std::vector<int> &,
        const Matrix<float> &, const Matrix<float> &, const Matrix<float> &,
        const Matrix<float> &, const Vector<float> &, const Vector<float> &);
    extern template CrossValidatedBlup<double> crossValidatedBLUP<double>(
        const std::vector<Matrix<double>> &, const std::vector<int> &,
        const Matrix<double> &, const Matrix<double> &, const Matrix<double> &,
        const Matrix<double> &, const Vector<double> &, const Vector<double> &);

    extern template void writeIndividualEffects<float>(
        const std::string &, const std::vector<std::string> &,
        const std::vector<std::string> &, const std::vector<int> &,
        const Vector<float> &, const Vector<float> &, const Matrix<float> &);
    extern template void writeIndividualEffects<double>(
        const std::string &, const std::vector<std::string> &,
        const std::vector<std::string> &, const std::vector<int> &,
        const Vector<double> &, const Vector<double> &, const Matrix<double> &);

    extern template void writeCrossValidatedEffects<float>(
        std::ofstream &, const std::string &, const std::vector<std::string> &,
        const std::vector<std::string> &, const std::vector<int> &,
        const Matrix<float> &, const Matrix<float> &);
    extern template void writeCrossValidatedEffects<double>(
        std::ofstream &, const std::string &, const std::vector<std::string> &,
        const std::vector<std::string> &, const std::vector<int> &,
        const Matrix<double> &, const Matrix<double> &);
}

#endif
