#include "analysis/reml/REMLAnalysis.h"

#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLFixedCorrelation.h"
#include "analysis/reml/REMLInitialization.h"
#include "analysis/reml/REMLInversion.h"
#include "analysis/reml/REMLOptimizer.h"
#include "analysis/reml/REMLPrediction.h"
#include "analysis/reml/REMLReducedModel.h"
#include "analysis/reml/REMLReport.h"
#include "analysis/reml/REMLSummary.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <fstream>
#include <optional>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

template <typename Scalar>
REMLOptimizer::UnivariateOptions makeOptions(
    const REMLAnalysis::Input<Scalar>& input) {
    REMLOptimizer::UnivariateOptions options;
    options.method = input.method;
    options.maxIterations = input.maxIterations;
    options.fixedVariance = input.fixedVariance;
    options.forceConverge = input.forceConverge;
    options.noConverge = input.noConverge;
    options.allowConstrainedRun = input.allowConstrainedRun;
    options.informationNotInvertible = input.informationNotInvertible;
    options.inversion = input.inversion;
    return options;
}

BivariateREML::CorrelationLayout correlationLayout(
    const std::vector<std::vector<int>>& layout) {
    BivariateREML::CorrelationLayout result;
    if (layout.size() > 0) result.trait1 = layout[0];
    if (layout.size() > 1) result.trait2 = layout[1];
    if (layout.size() > 2) result.covariance = layout[2];
    return result;
}

} // namespace

template <typename Scalar>
REMLAnalysis::Result<Scalar> REMLAnalysis::run(const Input<Scalar>& input) {
    if (!input.bivariate) {
        Vector<Scalar> centered = input.phenotype.array() - input.phenotype.mean();
        input.phenotypicVariance =
            centered.squaredNorm() / (input.sampleCount - 1.0);
        if (!(std::fabs(input.phenotypicVariance) < 1e30)) {
            LOGGER.e(0, "the phenotypic variance is infinite. Please check the missing data in your phenotype file. Missing values should be represented by \"NA\" or \"-9\".");
        }
    }

    const bool priorProportionsGiven = !input.priorProportions.empty();
    const bool priorVariancesGiven = !input.priorVariances.empty();
    const std::size_t requiredPriors =
        input.componentIndices.size() - (input.bivariate ? 0 : 1);
    if (priorProportionsGiven && input.priorProportions.size() < requiredPriors) {
        std::stringstream errmsg;
        errmsg << "in option --reml-priors. There are "
               << input.componentIndices.size() << " variance components. At least "
               << requiredPriors << " prior values should be specified.";
        LOGGER.e(0, errmsg.str());
    }
    if (priorVariancesGiven && input.priorVariances.size() < requiredPriors) {
        std::stringstream errmsg;
        errmsg << "in option --reml-priors-var. There are "
               << input.componentIndices.size() << " variance components. At least "
               << requiredPriors << " prior values should be specified.";
        LOGGER.e(0, errmsg.str());
    }

    LOGGER << "\nPerforming " << (input.bivariate ? "bivariate" : "")
           << " REML analysis ... (Note: may take hours depending on sample size)."
           << std::endl;
    if (input.sampleCount < 10) LOGGER.e(0, "sample size is too small.");
    LOGGER << input.sampleCount << " observations, " << input.covariates.cols()
           << " fixed effect(s), and " << input.componentIndices.size()
           << " variance component(s)(including residual variance)." << std::endl;

    const int sampleCount = input.sampleCount;
    const auto covariateCount = static_cast<int>(input.covariates.cols());
    const auto componentCount = static_cast<int>(input.componentIndices.size());
    Matrix<Scalar> inverseVX(sampleCount, covariateCount);
    Matrix<Scalar> inverseXtVX(covariateCount, covariateCount);
    Matrix<Scalar> information(componentCount, componentCount);
    Vector<Scalar> Py(sampleCount);
    Vector<Scalar> variance;

    REMLInitialization::Layout initialization;
    initialization.componentCount = componentCount;
    if (input.bivariate) {
        initialization.trait1 = input.layout[0];
        initialization.trait2 = input.layout[1];
        initialization.covariance = input.layout[2];
    } else {
        initialization.trait1.resize(componentCount);
        for (int i = 0; i < componentCount; i++) initialization.trait1[i] = i;
    }
    REMLInitialization::initialize(input.priorVariances, input.priorProportions,
                                   input.phenotypicVariance,
                                   input.secondPhenotypicVariance, initialization,
                                   variance);

    const bool priorVariance = priorVariancesGiven || priorProportionsGiven;
    REMLOptimizer::UnivariateOptions options = makeOptions(input);
    REMLOptimizer::UnivariateResult fit;
    if (input.bivariate) {
        const BivariateREML::CorrelationLayout layout = correlationLayout(input.layout);
        BivariateREML::CorrelationLayout originalLayout;
        if (!input.previousLayout.empty()) {
            originalLayout = correlationLayout(input.previousLayout);
        }
        const REMLOptimizer::BivariateInput<Scalar> driverInput{
            input.componentsSparse, input.componentIndices, layout, input.covariates,
            input.phenotype, input.variableNames, input.phenotypicVariance,
            priorVariance, input.noConstraint, input.ignoreResidualCovariance,
            input.noCorrelationConstraint, false, originalLayout,
            input.fixedCorrelationValues, input.originalComponentsSparse,
            input.vInverseMethod};
        fit = REMLOptimizer::runBivariate(driverInput, options, input.inverseV,
                                          input.projection, inverseVX, inverseXtVX,
                                          information, Py, variance);
    } else if (input.withinFamily) {
        const REMLOptimizer::WithinFamilyInput<Scalar> driverInput{
            input.componentsSparse, input.componentIndices, input.covariates,
            input.phenotype, input.variableNames, input.phenotypicVariance,
            priorVariance, input.noConstraint};
        fit = REMLOptimizer::runWithinFamily(driverInput, options, input.inverseV,
                                             input.projection, inverseVX,
                                             inverseXtVX, information, Py, variance);
    } else {
        const REMLOptimizer::UnivariateInput<Scalar> driverInput{
            input.components, input.componentIndices, input.covariates,
            input.phenotype, input.variableNames, input.phenotypicVariance,
            priorVariance, input.noConstraint};
        fit = REMLOptimizer::runUnivariate(driverInput, options, input.inverseV,
                                           input.projection, inverseVX, inverseXtVX,
                                           information, Py, variance);
    }
    input.method = fit.method;
    input.informationNotInvertible = fit.informationNotInvertible;
    const double logLikelihood = fit.logLikelihood;

    Matrix<Scalar> randomEffects;
    if (input.predictRandomEffects) {
        if (input.bivariate || input.withinFamily) {
            randomEffects = REMLPrediction::randomEffects(
                input.componentsSparse, input.componentIndices, Py, variance);
        } else {
            randomEffects = REMLPrediction::randomEffects(
                input.components, input.componentIndices, Py, variance);
        }
    }
    if (input.estimateFixedEffects) {
        input.fixedEffects = REMLPrediction::fixedEffects(inverseXtVX, inverseVX,
                                                          input.phenotype);
    }

    REMLSummary::VarianceLayout varianceLayout;
    if (input.bivariate) {
        varianceLayout.trait1 = input.layout[0];
        varianceLayout.trait2 = input.layout[1];
    } else {
        varianceLayout.trait1.resize(componentCount);
        for (int i = 0; i < componentCount; i++) varianceLayout.trait1[i] = i;
    }
    const REMLSummary::VpEstimates phenotypicVariance =
        REMLSummary::calculateVp(variance, information, varianceLayout);
    std::vector<REMLSummary::Estimate> heritability(componentCount - 1);
    const int numHeritability = static_cast<int>(heritability.size());
    for (int i = 0; i < numHeritability; i++) {
        heritability[i] =
            REMLSummary::calculateHsq(variance, information, varianceLayout, phenotypicVariance, i);
    }

    double reducedLogLikelihood = 0.0;
    double likelihoodRatio = 0.0;
    if (!input.noLikelihoodRatioTest) {
        REMLOptimizer::UnivariateOptions reducedOptions = makeOptions(input);
        const REMLReducedModel::Input<Scalar> reducedInput{
            input.components, input.componentIndices, input.reducedComponentIndices,
            input.covariates, input.phenotype, input.variableNames,
            input.phenotypicVariance, input.noConstraint};
        const REMLReducedModel::Result reduced =
            REMLReducedModel::evaluate(reducedInput, reducedOptions, input.inverseV,
                                       input.projection);
        input.method = reduced.method;
        input.informationNotInvertible = reduced.informationNotInvertible;
        reducedLogLikelihood = reduced.logLikelihood;
        likelihoodRatio =
            REMLOptimizer::nonnegativeLikelihoodRatio(logLikelihood,
                                                      reducedLogLikelihood);
    }

    double fixedCorrelationLogLikelihood = 0.0;
    if (input.bivariate && !input.fixedCorrelationValues.empty()) {
        REMLOptimizer::UnivariateOptions fixedOptions = makeOptions(input);
        const BivariateREML::CorrelationLayout layout = correlationLayout(input.layout);
        input.previousLayout = input.layout;
        input.originalComponentsSparse = input.componentsSparse;
        const REMLFixedCorrelation::Input<Scalar> fixedInput{
            input.fixedCorrelationValues, layout, input.componentIndices, variance,
            input.componentsSparse, input.originalComponentsSparse, input.covariates,
            input.phenotype, input.variableNames, input.phenotypicVariance,
            input.noConstraint, input.ignoreResidualCovariance,
            input.noCorrelationConstraint, input.vInverseMethod};
        const REMLFixedCorrelation::Result fixed =
            REMLFixedCorrelation::evaluate(fixedInput, fixedOptions, input.inverseV,
                                           input.projection);
        input.method = fixed.method;
        input.informationNotInvertible = fixed.informationNotInvertible;
        fixedCorrelationLogLikelihood = fixed.logLikelihood;
        likelihoodRatio = REMLOptimizer::nonnegativeLikelihoodRatio(
            logLikelihood, fixedCorrelationLogLikelihood);
    }

    if (input.associationOnly) {
        Result<Scalar> result;
        result.variance = variance;
        return result;
    }

    std::optional<BivariateREML::CorrelationLayout> bivariateLayout;
    if (input.bivariate) bivariateLayout = correlationLayout(input.layout);
    std::optional<REMLReport::ReducedModel> reducedModel;
    if (!input.noLikelihoodRatioTest && componentCount > 1) {
        reducedModel = REMLReport::ReducedModel{
            reducedLogLikelihood,
            static_cast<std::size_t>(componentCount - input.reducedComponentIndices.size())};
    }
    std::optional<REMLReport::FixedCorrelationModel> fixedCorrelationModel;
    if (input.bivariate && !input.fixedCorrelationValues.empty()) {
        fixedCorrelationModel = REMLReport::FixedCorrelationModel{
            fixedCorrelationLogLikelihood, input.fixedCorrelationValues};
    }

    const REMLReport::Input<Scalar> report{
        variance, information, input.fixedEffects, inverseXtVX, varianceLayout, phenotypicVariance,
        heritability, bivariateLayout, input.variableNames, input.heritabilityNames,
        input.trait1, input.trait2,
        !input.forceConverge || !input.informationNotInvertible, logLikelihood,
        likelihoodRatio, reducedModel, fixedCorrelationModel, input.sampleCount,
        input.estimateFixedEffects, input.estimateFixedEffectVariance,
        input.outputPrefix};
    REMLReport::write(report);

    if (input.predictRandomEffects) {
        const std::string randomEffectFile = input.outputPrefix + ".indi.blp";
        REMLPrediction::writeIndividualEffects(
            randomEffectFile, input.familyIds, input.individualIds, input.keep, Py,
            variance, randomEffects);
    }

    if (input.crossValidation) {
        const std::string randomEffectFile = input.outputPrefix + ".indi.cvblp";
        std::ofstream randomEffectOutput(randomEffectFile.c_str());
        double logdet = 0.0;
        REMLInversion::invertV(input.components, input.componentIndices, sampleCount,
                               variance, input.inversion, input.inverseV, logdet);
        REMLInversion::invertP(input.inverseV, input.covariates, input.inversion,
                               inverseVX, inverseXtVX, input.projection);
        const REMLPrediction::CrossValidatedBlup<Scalar> prediction =
            REMLPrediction::crossValidatedBLUP(
                input.components, input.componentIndices, input.inverseV, inverseVX,
                inverseXtVX, input.covariates, input.phenotype, variance);
        input.fixedEffects = prediction.fixedEffects;
        REMLPrediction::writeCrossValidatedEffects(
            randomEffectOutput, randomEffectFile, input.familyIds,
            input.individualIds, input.keep, prediction.bBlups, prediction.cvBlups);
    }

    Result<Scalar> result;
    result.variance = variance;
    return result;
}

template REMLAnalysis::Result<float> REMLAnalysis::run<float>(const Input<float>&);
template REMLAnalysis::Result<double> REMLAnalysis::run<double>(const Input<double>&);
