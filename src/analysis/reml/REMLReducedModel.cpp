#include "analysis/reml/REMLReducedModel.h"

#include "analysis/reml/REMLInitialization.h"
#include "analysis/reml/REMLOptimizer.h"

#include "infra/Logger.h"

#include <algorithm>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

std::vector<int> REMLReducedModel::selectComponents(
    const std::vector<int>& fullIndices, std::vector<int>& drop) {
    std::vector<int> reduced = fullIndices;
    std::stable_sort(drop.begin(), drop.end());
    drop.erase(std::unique(drop.begin(), drop.end()), drop.end());
    const int numDropped = static_cast<int>(drop.size());
    for (int i = numDropped - 1; i >= 0; i--) {
        if (drop[i] < 1 || drop[i] > static_cast<int>(fullIndices.size()) - 1) {
            std::stringstream errmsg;
            errmsg << "there " << (fullIndices.size() > 2 ? "are" : "is")
                   << " only " << fullIndices.size() - 1
                   << " genetic variance component in the model. You can't drop the "
                   << drop[i] << "-th component.";
            LOGGER.e(0, errmsg.str());
        }
        reduced.erase(reduced.begin() + drop[i] - 1);
    }
    if (fullIndices.size() == reduced.size()) {
        LOGGER.e(0, "no component has been dropped from the model. Please check the --reml-lrt option.");
    }
    return reduced;
}

template <typename Scalar>
REMLReducedModel::Result REMLReducedModel::evaluate(
    const Input<Scalar>& input, const REMLOptimizer::UnivariateOptions& options,
    Matrix<Scalar>& inverseV, Matrix<Scalar>& projection) {
    Result result;
    result.method = options.method;
    result.informationNotInvertible = options.informationNotInvertible;
    if (input.componentIndices.size() == 1) return result;

    const bool multiComponent =
        input.componentIndices.size() - input.reducedComponentIndices.size() > 1;
    LOGGER << "\nCalculating the logLikelihood for the reduced model ...\n(variance component"
           << (multiComponent ? "s " : " ");
    const int numComponents = static_cast<int>(input.componentIndices.size());
    for (int i = 0; i < numComponents - 1; i++) {
        const int component = input.componentIndices[i];
        if (std::find(input.reducedComponentIndices.begin(),
                      input.reducedComponentIndices.end(), component) == input.reducedComponentIndices.end()) {
            LOGGER << component + 1 << " ";
        }
    }
    LOGGER << (multiComponent ? "are" : "is") << " dropped from the model)" << std::endl;

    REMLInitialization::Layout layout;
    layout.componentCount = static_cast<int>(input.reducedComponentIndices.size());
    layout.trait1.resize(layout.componentCount);
    for (int i = 0; i < layout.componentCount; i++) layout.trait1[i] = i;

    Vector<Scalar> variance;
    REMLInitialization::initialize(std::vector<double>(), std::vector<double>(),
                                   input.phenotypicVariance, 0.0, layout, variance);

    const auto sampleCount = static_cast<int>(input.phenotype.size());
    const auto covariateCount = static_cast<int>(input.covariates.cols());
    Matrix<Scalar> inverseVX(sampleCount, covariateCount);
    Matrix<Scalar> inverseXtVX(covariateCount, covariateCount);
    Matrix<Scalar> information(layout.componentCount, layout.componentCount);
    Vector<Scalar> Py(sampleCount);

    const REMLOptimizer::UnivariateInput<Scalar> driverInput{
        input.components, input.reducedComponentIndices, input.covariates,
        input.phenotype, input.variableNames, input.phenotypicVariance, false,
        input.noConstraint};
    const REMLOptimizer::UnivariateResult driverResult =
        REMLOptimizer::runUnivariate(driverInput, options, inverseV, projection,
                                     inverseVX, inverseXtVX, information, Py, variance);
    result.logLikelihood = driverResult.logLikelihood;
    result.method = driverResult.method;
    result.informationNotInvertible = driverResult.informationNotInvertible;
    return result;
}

template REMLReducedModel::Result REMLReducedModel::evaluate<float>(
    const Input<float>&, const REMLOptimizer::UnivariateOptions&, Matrix<float>&,
    Matrix<float>&);
template REMLReducedModel::Result REMLReducedModel::evaluate<double>(
    const Input<double>&, const REMLOptimizer::UnivariateOptions&, Matrix<double>&,
    Matrix<double>&);
