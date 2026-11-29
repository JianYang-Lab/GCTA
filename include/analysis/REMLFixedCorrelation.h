#ifndef REML_FIXED_CORRELATION_H
#define REML_FIXED_CORRELATION_H

#include "analysis/BivariateREML.h"
#include "analysis/REMLOptimizer.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <string>
#include <vector>

namespace REMLFixedCorrelation {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    template<typename Scalar>
    using Sparse = BivariateREML::Sparse<Scalar>;
    template<typename Scalar>
    using Components = BivariateREML::Components<Scalar>;

    // Inputs of the fixed-correlation likelihood. fixedCorrelationValues is
    // truncated in place to at most one value per genetic component, which the
    // caller observes. layout and componentIndices describe the full model and
    // are never written back; the covariance-reduced model is derived locally.
    // components is the live legacy _Asp, rewritten by the fixed-correlation
    // update; originalComponents is the saved _Asp_prev and stays untouched.
    // previousVariance and vInverseMethod are the live legacy prev_varcmp and
    // _V_inv_mtd.
    template<typename Scalar>
    struct Input {
        std::vector<double> &fixedCorrelationValues;
        const BivariateREML::CorrelationLayout &layout;
        const std::vector<int> &componentIndices;
        const Vector<Scalar> &previousVariance;
        Components<Scalar> &components;
        const Components<Scalar> &originalComponents;
        const Matrix<Scalar> &covariates;
        const Vector<Scalar> &phenotype;
        const std::vector<std::string> &variableNames;
        double phenotypicVariance;
        bool noConstraint;
        bool ignoreResidualCovariance;
        bool noCorrelationConstraint;
        int &vInverseMethod;
    };

    struct Result {
        double logLikelihood = -1e20;
        int method = 0;
        bool informationNotInvertible = false;
    };

    // Builds the covariance-reduced model, starts it from the absolute values
    // of previousVariance (0.1 when below 1e-30), and runs the bivariate
    // driver without prior variance. inverseV and projection are the legacy
    // _Vi and _P slots, which the driver rewrites.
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
