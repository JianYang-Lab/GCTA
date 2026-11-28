#ifndef REML_OPTIMIZER_H
#define REML_OPTIMIZER_H

#include "analysis/REMLInversion.h"

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace REMLOptimizer {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    // The sum is evaluated left to right as (logdetCovariates + logdetVariance)
    // + projectedPhenotype; the grouping is part of the legacy result.
    double restrictedLogLikelihood(double logdetCovariates, double logdetVariance,
                                   double projectedPhenotype);

    // Twice the difference, clamped to zero only when the result is negative so
    // that an exact or signed-zero difference is preserved.
    double nonnegativeLikelihoodRatio(double fullLogLikelihood, double reducedLogLikelihood);

    // Relative change in the variance components and the log-likelihood change
    // must both satisfy their legacy strict thresholds.
    template<typename Scalar>
    bool hasConverged(const Vector<Scalar> &current, const Vector<Scalar> &previous,
                      double dlogL);

    // Inputs of the univariate driver. Components are referenced by
    // componentIndices, which is the legacy _r_indx order and may skip
    // positions; variableNames is indexed by the component index.
    template<typename Scalar>
    struct UnivariateInput {
        const std::vector<Matrix<Scalar>> &components;
        const std::vector<int> &componentIndices;
        const Matrix<Scalar> &covariates;
        const Vector<Scalar> &phenotype;
        const std::vector<std::string> &variableNames;
        double phenotypicVariance;
        bool priorVariance;
        bool noConstraint;
    };

    struct UnivariateOptions {
        int method = 0;
        int maxIterations = 0;
        bool fixedVariance = false;
        bool forceConverge = false;
        bool noConverge = false;
        bool allowConstrainedRun = false;
        // Live state carried between driver calls, as _reml_AI_not_invertible is.
        bool informationNotInvertible = false;
        REMLInversion::Policy inversion;
    };

    struct UnivariateResult {
        double logLikelihood = -1e20;
        int method = 0;
        bool informationNotInvertible = false;
    };

    // Runs the legacy univariate iteration loop. The caller supplies the live
    // inverse V, projection and phenotype projection slots; inverseVX is Vi X
    // and inverseXtVX is the inverse of X' Vi X, as the legacy calcu_P leaves
    // them. The failure rollback deliberately leaves the projection untouched.
    template<typename Scalar>
    UnivariateResult runUnivariate(const UnivariateInput<Scalar> &input,
                                   const UnivariateOptions &options,
                                   Matrix<Scalar> &inverseV,
                                   Matrix<Scalar> &projection,
                                   Matrix<Scalar> &inverseVX,
                                   Matrix<Scalar> &inverseXtVX,
                                   Matrix<Scalar> &information,
                                   Vector<Scalar> &Py,
                                   Vector<Scalar> &variance);

    extern template bool hasConverged<float>(const Vector<float> &, const Vector<float> &,
        double);
    extern template bool hasConverged<double>(const Vector<double> &, const Vector<double> &,
        double);

    extern template UnivariateResult runUnivariate<float>(const UnivariateInput<float> &,
        const UnivariateOptions &, Matrix<float> &, Matrix<float> &, Matrix<float> &,
        Matrix<float> &, Matrix<float> &, Vector<float> &, Vector<float> &);
    extern template UnivariateResult runUnivariate<double>(const UnivariateInput<double> &,
        const UnivariateOptions &, Matrix<double> &, Matrix<double> &, Matrix<double> &,
        Matrix<double> &, Matrix<double> &, Vector<double> &, Vector<double> &);
}

#endif
