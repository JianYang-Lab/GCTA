#ifndef REML_ANALYSIS_H
#define REML_ANALYSIS_H

#include "analysis/REMLInversion.h"
#include "analysis/REMLReport.h"

#include "infra/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <string>
#include <vector>

namespace REMLAnalysis {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    template<typename Scalar>
    using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
    template<typename Scalar>
    using Components = SparseComponentVector<Scalar>;

    // The post-fit orchestration of one legacy gcta::reml call. components is
    // the dense legacy _A, used by the univariate fit, the reduced model, and
    // cross-validation; componentsSparse is the legacy _Asp, used by the
    // bivariate and within-family fits and by their random effects.
    // componentIndices is the full _r_indx order and may skip positions;
    // reducedComponentIndices is the legacy _r_indx_drop. phenotypicVariance is
    // _y_Ssq, which is recomputed only for a univariate fit. The live slots
    // inverseV, projection, method, informationNotInvertible, vInverseMethod,
    // componentsSparse, originalComponentsSparse, previousLayout,
    // fixedCorrelationValues and fixedEffects are read and written in the
    // legacy order.
    template<typename Scalar>
    struct Input {
        const std::vector<Matrix<Scalar>> &components;
        const std::vector<int> &componentIndices;
        const std::vector<int> &reducedComponentIndices;
        const Matrix<Scalar> &covariates;
        const Vector<Scalar> &phenotype;
        const std::vector<std::string> &variableNames;
        const std::vector<std::string> &heritabilityNames;
        int sampleCount;
        double &phenotypicVariance;
        double secondPhenotypicVariance;
        const std::vector<double> &priorProportions;
        const std::vector<double> &priorVariances;
        bool bivariate;
        bool withinFamily;
        bool ignoreResidualCovariance;
        bool noCorrelationConstraint;
        int maxIterations;
        bool fixedVariance;
        bool forceConverge;
        bool noConverge;
        bool allowConstrainedRun;
        REMLInversion::Policy inversion;
        Matrix<Scalar> &inverseV;
        Matrix<Scalar> &projection;
        int &method;
        bool &informationNotInvertible;
        int &vInverseMethod;
        Components<Scalar> &componentsSparse;
        Components<Scalar> &originalComponentsSparse;
        const std::vector<std::vector<int>> &layout;
        std::vector<std::vector<int>> &previousLayout;
        std::vector<double> &fixedCorrelationValues;
        bool predictRandomEffects;
        bool estimateFixedEffects;
        bool estimateFixedEffectVariance;
        bool noConstraint;
        bool noLikelihoodRatioTest;
        bool associationOnly;
        bool crossValidation;
        Vector<Scalar> &fixedEffects;
        REMLReport::CaseControl trait1;
        REMLReport::CaseControl trait2;
        const std::vector<std::string> &familyIds;
        const std::vector<std::string> &individualIds;
        const std::vector<int> &keep;
        std::string outputPrefix;
    };

    // The variance is always the full-model estimate, even when the reduced or
    // fixed-correlation model moved the live inverse V and projection.
    template<typename Scalar>
    struct Result {
        Vector<Scalar> variance;
    };

    // Fits the full model, then the reduced and fixed-correlation models in the
    // legacy order, and writes the requested report and individual effect
    // files. An association-only run stops after the requested likelihood
    // evaluations and returns the full-fit variance without touching any file.
    template<typename Scalar>
    Result<Scalar> run(const Input<Scalar> &input);

    extern template Result<float> run<float>(const Input<float> &);
    extern template Result<double> run<double>(const Input<double> &);
}

#endif
