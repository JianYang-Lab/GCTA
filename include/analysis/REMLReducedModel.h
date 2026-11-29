#ifndef REML_REDUCED_MODEL_H
#define REML_REDUCED_MODEL_H

#include "analysis/REMLOptimizer.h"

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace REMLReducedModel {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    // Inputs of the reduced-model likelihood. componentIndices is the full
    // model (legacy _r_indx); reducedComponentIndices is the model actually
    // fitted (legacy _r_indx_drop). Both may skip positions, and variableNames
    // is indexed by the component index.
    template<typename Scalar>
    struct Input {
        const std::vector<Matrix<Scalar>> &components;
        const std::vector<int> &componentIndices;
        const std::vector<int> &reducedComponentIndices;
        const Matrix<Scalar> &covariates;
        const Vector<Scalar> &phenotype;
        const std::vector<std::string> &variableNames;
        double phenotypicVariance;
        bool noConstraint;
    };

    struct Result {
        double logLikelihood = 0.0;
        int method = 0;
        bool informationNotInvertible = false;
    };

    // Resolves the --reml-lrt drop list against the full model. Each entry is a
    // one-based position among the fitted genetic components, so it addresses
    // the full index list rather than the component values. drop is sorted and
    // deduplicated in place, and the returned list removes those positions in
    // descending order; fullIndices is not modified.
    std::vector<int> selectComponents(const std::vector<int> &fullIndices,
                                      std::vector<int> &drop);

    // Starts from the equal-variance default of the reduced model and returns
    // its restricted log likelihood and the driver's live state. inverseV and
    // projection are the legacy _Vi and _P slots; the driver rewrites them. A
    // full model with a single component returns before touching any of them.
    template<typename Scalar>
    Result evaluate(const Input<Scalar> &input,
                    const REMLOptimizer::UnivariateOptions &options,
                    Matrix<Scalar> &inverseV, Matrix<Scalar> &projection);

    extern template Result evaluate<float>(const Input<float> &,
        const REMLOptimizer::UnivariateOptions &, Matrix<float> &, Matrix<float> &);
    extern template Result evaluate<double>(const Input<double> &,
        const REMLOptimizer::UnivariateOptions &, Matrix<double> &, Matrix<double> &);
}

#endif
