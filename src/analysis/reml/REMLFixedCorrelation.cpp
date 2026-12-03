#include "analysis/reml/REMLFixedCorrelation.h"

#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLOptimizer.h"

#include "infra/Logger.h"

#include <cmath>
#include <ostream>
#include <vector>

template <typename Scalar>
REMLFixedCorrelation::Result REMLFixedCorrelation::evaluate(
    const Input<Scalar>& input, const REMLOptimizer::UnivariateOptions& options,
    Matrix<Scalar>& inverseV, Matrix<Scalar>& projection) {
    const int maximumFixedValues =
        static_cast<int>(input.layout.trait1.size()) - 1;
    if (static_cast<int>(input.fixedCorrelationValues.size()) > maximumFixedValues) {
        input.fixedCorrelationValues.resize(maximumFixedValues);
    }

    LOGGER << "\nCalculating the logLikelihood for the model with the genetic correlation"
           << (input.fixedCorrelationValues.size() > 1 ? "s" : "")
           << " being fixed at ";
    const int numFixedValues = static_cast<int>(input.fixedCorrelationValues.size());
    for (int i = 0; i < numFixedValues - 1; i++) {
        LOGGER << input.fixedCorrelationValues[i] << "\t";
    }
    LOGGER << input.fixedCorrelationValues[input.fixedCorrelationValues.size() - 1]
           << std::endl;

    BivariateREML::CorrelationLayout reducedLayout(input.layout);
    std::vector<int> reducedComponentIndices(input.componentIndices);
    const int numTrait1Positions = static_cast<int>(input.layout.trait1.size());
    const int numTrait2Positions = static_cast<int>(input.layout.trait2.size());
    for (int i = numFixedValues - 1; i >= 0; i--) {
        for (int j = i + 1; j < numTrait1Positions; j++) {
            reducedLayout.trait1[j]--;
        }
        for (int j = i + 1; j < numTrait2Positions; j++) {
            reducedLayout.trait2[j]--;
        }
        // The full layout keeps every trait position, but covariance entries
        // already removed by a later fixed value lie past the shrunk vector and
        // cannot affect the reduced model.
        const int numCovariances = static_cast<int>(reducedLayout.covariance.size());
        for (int j = i + 1; j < numCovariances; j++) {
            reducedLayout.covariance[j]--;
        }
        reducedComponentIndices.erase(reducedComponentIndices.begin() + reducedLayout.covariance[i]);
        reducedLayout.covariance.erase(reducedLayout.covariance.begin() + i);
    }

    Vector<Scalar> variance(reducedComponentIndices.size());
    for (std::size_t i = 0; i < reducedComponentIndices.size(); i++) {
        variance[i] = std::fabs(input.previousVariance[reducedComponentIndices[i]]);
        if (variance[i] < 1.0e-30) variance[i] = 0.1;
    }

    const auto sampleCount = static_cast<int>(input.phenotype.size());
    const auto covariateCount = static_cast<int>(input.covariates.cols());
    Matrix<Scalar> inverseVX(sampleCount, covariateCount);
    Matrix<Scalar> inverseXtVX(covariateCount, covariateCount);
    Matrix<Scalar> information(reducedComponentIndices.size(),
                               reducedComponentIndices.size());
    Vector<Scalar> Py(sampleCount);

    const REMLOptimizer::BivariateInput<Scalar> driverInput{
        input.components, reducedComponentIndices, reducedLayout, input.covariates,
        input.phenotype, input.variableNames, input.phenotypicVariance, false,
        input.noConstraint, input.ignoreResidualCovariance,
        input.noCorrelationConstraint, true, input.layout,
        input.fixedCorrelationValues, input.originalComponents, input.vInverseMethod};
    const REMLOptimizer::UnivariateResult driverResult = REMLOptimizer::runBivariate(
        driverInput, options, inverseV, projection, inverseVX, inverseXtVX, information,
        Py, variance);

    Result result;
    result.logLikelihood = driverResult.logLikelihood;
    result.method = driverResult.method;
    result.informationNotInvertible = driverResult.informationNotInvertible;
    return result;
}

template REMLFixedCorrelation::Result REMLFixedCorrelation::evaluate<float>(
    const Input<float>&, const REMLOptimizer::UnivariateOptions&, Matrix<float>&,
    Matrix<float>&);
template REMLFixedCorrelation::Result REMLFixedCorrelation::evaluate<double>(
    const Input<double>&, const REMLOptimizer::UnivariateOptions&, Matrix<double>&,
    Matrix<double>&);
