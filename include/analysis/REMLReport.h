#ifndef REML_REPORT_H
#define REML_REPORT_H

#include "analysis/BivariateREML.h"
#include "analysis/REMLSummary.h"

#include <Eigen/Dense>

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace REMLReport {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    // A trait is on the liability scale when it is case-control and a
    // prevalence above -1 was supplied. Case proportion and prevalence stay
    // separate because the console and file gates use them differently.
    struct CaseControl {
        bool isCaseControl = false;
        double caseProportion = 0.0;
        double prevalence = -1.0;
    };

    struct ReducedModel {
        double logLikelihood = 0.0;
        std::size_t degreesOfFreedom = 0;
    };

    struct FixedCorrelationModel {
        double logLikelihood = 0.0;
        std::vector<double> values;
    };

    // Everything the summary report prints or writes. varianceComponents,
    // information, fixedEffects and fixedEffectCovariance are the legacy
    // varcmp, Hi, _b and Xt_Vi_X_i; varianceLayout, vp and heritability are the
    // already calculated summary values. bivariate is empty for a univariate
    // analysis, and variableNames/heritabilityNames index the same positions as
    // the legacy _var_name/_hsq_name.
    template<typename Scalar>
    struct Input {
        const Vector<Scalar> &varianceComponents;
        const Matrix<Scalar> &information;
        const Vector<Scalar> &fixedEffects;
        const Matrix<Scalar> &fixedEffectCovariance;
        REMLSummary::VarianceLayout varianceLayout;
        REMLSummary::VpEstimates vp;
        std::vector<REMLSummary::Estimate> heritability;
        std::optional<BivariateREML::CorrelationLayout> bivariate;
        const std::vector<std::string> &variableNames;
        const std::vector<std::string> &heritabilityNames;
        CaseControl trait1;
        CaseControl trait2;
        bool printInformation = false;
        double logLikelihood = 0.0;
        double likelihoodRatio = 0.0;
        std::optional<ReducedModel> reducedModel;
        std::optional<FixedCorrelationModel> fixedCorrelationModel;
        int sampleCount = 0;
        bool estimateFixedEffects = false;
        bool estimateFixedEffectVariance = false;
        std::string outputPrefix;
    };

    // Prints the console summary and writes <outputPrefix>.hsq. Formatting is
    // left on the logger and file streams exactly where the legacy code left
    // it; nothing is restored on return.
    template<typename Scalar>
    void write(const Input<Scalar> &input);

    extern template void write<float>(const Input<float> &);
    extern template void write<double>(const Input<double> &);
}

#endif
