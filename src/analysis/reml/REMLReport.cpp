#include "analysis/reml/REMLReport.h"

#include "analysis/reml/BivariateREML.h"
#include "analysis/stat/Distributions.h"
#include "analysis/stat/LiabilityScale.h"
#include "analysis/reml/REMLSummary.h"

#include "infra/Logger.h"

#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <ios>
#include <ostream>
#include <string>
#include <vector>

namespace {

bool active(const REMLReport::CaseControl& trait) {
    return trait.isCaseControl && trait.prevalence > -1.0;
}

double halfChiSquareUpper(std::size_t degreesOfFreedom, double statistic) {
    return 0.5 * Distributions::chiSquareUpper(
                     static_cast<double>(degreesOfFreedom), statistic);
}

} // namespace

template <typename Scalar>
void REMLReport::write(const Input<Scalar>& input) {
    const auto componentCount = static_cast<int>(input.varianceComponents.size());
    const bool bivariate = input.bivariate.has_value();

    REMLSummary::Estimate sumHsq;
    if (!bivariate && componentCount > 2) {
        sumHsq = REMLSummary::calculateSumHsq(
            input.varianceComponents, input.information, input.varianceLayout,
            input.phenotypicVariance);
    }

    LOGGER << "\nSummary result of REML analysis:" << std::endl;
    LOGGER << "Source\tVariance\tSE" << std::fixed << LOGGER.setprecision(6)
           << std::endl;
    for (int i = 0; i < componentCount; i++) {
        LOGGER << input.variableNames[i] << "\t" << input.varianceComponents[i]
               << "\t" << std::sqrt(input.information(i, i)) << std::endl;
    }
    if (bivariate) {
        LOGGER << "Vp_tr1\t" << input.phenotypicVariance.trait1.estimate << "\t"
               << std::sqrt(input.phenotypicVariance.trait1.samplingVariance) << std::endl;
        LOGGER << "Vp_tr2\t" << input.phenotypicVariance.trait2.estimate << "\t"
               << std::sqrt(input.phenotypicVariance.trait2.samplingVariance) << std::endl;
        const int numTraitPairs = static_cast<int>(input.bivariate->trait1.size()) - 1;
        for (int i = 0, j = 0; i < numTraitPairs;
             i++, j += 2) {
            const REMLSummary::Estimate& trait1 =
                input.heritability[input.bivariate->trait1[i]];
            LOGGER << input.heritabilityNames[j] << "\t" << trait1.estimate << "\t"
                   << std::sqrt(trait1.samplingVariance) << std::endl;
            const REMLSummary::Estimate& trait2 =
                input.heritability[input.bivariate->trait2[i]];
            LOGGER << input.heritabilityNames[j + 1] << "\t" << trait2.estimate
                   << "\t" << std::sqrt(trait2.samplingVariance) << std::endl;
        }
    } else {
        LOGGER << "Vp\t" << input.phenotypicVariance.trait1.estimate << "\t"
               << std::sqrt(input.phenotypicVariance.trait1.samplingVariance) << std::endl;
        for (std::size_t i = 0; i < input.heritability.size(); i++) {
            LOGGER << input.heritabilityNames[i] << "\t"
                   << input.heritability[i].estimate << "\t"
                   << std::sqrt(input.heritability[i].samplingVariance) << std::endl;
        }
        if (componentCount > 2) {
            LOGGER << "\nSum of V(G)/Vp\t" << sumHsq.estimate << "\t"
                   << std::sqrt(sumHsq.samplingVariance) << std::endl;
        }
    }

    if (active(input.trait1) || active(input.trait2)) {
        LOGGER << "The estimate of variance explained on the observed scale is transformed to that on the underlying liability scale:"
               << std::endl;
        if (bivariate) {
            if (input.trait1.isCaseControl) {
                LOGGER << "Proportion of cases in the sample = "
                       << input.trait1.caseProportion
                       << " for trait #1; User-specified disease prevalence = "
                       << input.trait1.prevalence << " for trait #1" << std::endl;
            }
            if (input.trait2.isCaseControl) {
                LOGGER << "Proportion of cases in the sample = "
                       << input.trait2.caseProportion
                       << " for trait #2; User-specified disease prevalence = "
                       << input.trait2.prevalence << " for trait #2" << std::endl;
            }
            const int numTraitPairs = static_cast<int>(input.bivariate->trait1.size()) - 1;
            for (int i = 0, j = 0;
                 i < numTraitPairs;
                 i++, j += 2) {
                if (input.trait1.isCaseControl) {
                    const REMLSummary::Estimate& trait1 =
                        input.heritability[input.bivariate->trait1[i]];
                    LOGGER << input.heritabilityNames[j] << "_L\t"
                           << LiabilityScale::transformHeritability(
                                  input.trait1.caseProportion,
                                  input.trait1.prevalence, trait1.estimate)
                           << "\t"
                           << LiabilityScale::transformHeritability(
                                  input.trait1.caseProportion,
                                  input.trait1.prevalence,
                                  std::sqrt(trait1.samplingVariance))
                           << std::endl;
                }
                if (input.trait2.isCaseControl) {
                    const REMLSummary::Estimate& trait2 =
                        input.heritability[input.bivariate->trait2[i]];
                    LOGGER << input.heritabilityNames[j + 1] << "_L\t"
                           << LiabilityScale::transformHeritability(
                                  input.trait2.caseProportion,
                                  input.trait2.prevalence, trait2.estimate)
                           << "\t"
                           << LiabilityScale::transformHeritability(
                                  input.trait2.caseProportion,
                                  input.trait2.prevalence,
                                  std::sqrt(trait2.samplingVariance))
                           << std::endl;
                }
            }
        } else {
            LOGGER << "(Proportion of cases in the sample = "
                   << input.trait1.caseProportion
                   << "; User-specified disease prevalence = "
                   << input.trait1.prevalence << ")" << std::endl;
            for (std::size_t i = 0; i < input.heritability.size(); i++) {
                LOGGER << input.heritabilityNames[i] << "_L\t"
                       << LiabilityScale::transformHeritability(
                              input.trait1.caseProportion,
                              input.trait1.prevalence,
                              input.heritability[i].estimate)
                       << "\t"
                       << LiabilityScale::transformHeritability(
                              input.trait1.caseProportion,
                              input.trait1.prevalence,
                              std::sqrt(input.heritability[i].samplingVariance))
                       << std::endl;
            }
            if (componentCount > 2) {
                LOGGER << "\nSum of V(G)_L/Vp\t"
                       << LiabilityScale::transformHeritability(
                              input.trait1.caseProportion,
                              input.trait1.prevalence, sumHsq.estimate)
                       << "\t"
                       << LiabilityScale::transformHeritability(
                              input.trait1.caseProportion,
                              input.trait1.prevalence,
                              std::sqrt(sumHsq.samplingVariance))
                       << std::endl;
            }
        }
    }

    Vector<Scalar> correlation;
    Vector<Scalar> correlationVariance;
    std::vector<std::string> correlationNames;
    if (bivariate) {
        BivariateREML::calculateCorrelation(
            input.varianceComponents, input.information, *input.bivariate,
            correlation, correlationVariance, correlationNames);
        for (std::size_t i = 0; i < correlationNames.size(); i++) {
            LOGGER << correlationNames[i] << "\t" << correlation[i] << "\t"
                   << std::sqrt(correlationVariance[i]) << std::endl;
        }
    }

    if (input.printInformation) {
        LOGGER << "\nSampling variance/covariance of the estimates of variance components:"
               << std::endl;
        for (int i = 0; i < componentCount; i++) {
            for (int j = 0; j < componentCount; j++) {
                LOGGER << std::scientific << input.information(i, j) << "\t";
            }
            LOGGER << std::endl;
        }
    }

    if (input.estimateFixedEffects) {
        LOGGER << std::endl;
        LOGGER << "Estimate" << (input.fixedEffectCovariance.rows() > 1 ? "s" : "")
               << " of fixed effect"
               << (input.fixedEffectCovariance.rows() > 1 ? "s" : "") << ":" << std::endl;
        LOGGER << "\nSource\tEstimate\tSE" << std::endl;
        const int numFixedEffects = static_cast<int>(input.fixedEffectCovariance.rows());
        for (int i = 0; i < numFixedEffects; i++) {
            if (i == 0) LOGGER << "mean\t";
            else LOGGER << "X_" << i + 1 << "\t";
            LOGGER << std::fixed << input.fixedEffects[i] << "\t"
                   << std::sqrt(input.fixedEffectCovariance(i, i)) << std::endl;
        }
    }

    if (input.estimateFixedEffectVariance) {
        LOGGER << std::endl;
        LOGGER << "Variance-covariance matrix of the estimated fixed effect"
               << (input.fixedEffectCovariance.rows() > 1 ? "s" : "") << ":" << std::endl;
        const int numFixedEffects = static_cast<int>(input.fixedEffectCovariance.rows());
        const int numFixedEffectColumns = static_cast<int>(input.fixedEffectCovariance.cols());
        for (int i = 0; i < numFixedEffects;
             i++) {
            for (int j = 0; j < numFixedEffectColumns;
                 j++) {
                LOGGER << std::fixed << input.fixedEffectCovariance(i, j) << "\t";
            }
            LOGGER << std::endl;
        }
    }

    const std::string reportFile = input.outputPrefix + ".hsq";
    std::ofstream report(reportFile.c_str());
    if (!report) LOGGER.e(0, "cannot open the file [" + reportFile + "] to write.");
    report << "Source\tVariance\tSE" << std::setiosflags(std::ios::fixed)
           << std::setprecision(6) << std::endl;
    for (int i = 0; i < componentCount; i++) {
        report << input.variableNames[i] << "\t" << input.varianceComponents[i]
               << "\t" << std::sqrt(input.information(i, i)) << std::endl;
    }
    if (bivariate) {
        report << "Vp_tr1\t" << input.phenotypicVariance.trait1.estimate << "\t"
               << std::sqrt(input.phenotypicVariance.trait1.samplingVariance) << std::endl;
        report << "Vp_tr2\t" << input.phenotypicVariance.trait2.estimate << "\t"
               << std::sqrt(input.phenotypicVariance.trait2.samplingVariance) << std::endl;
        const int numTraitPairs = static_cast<int>(input.bivariate->trait1.size()) - 1;
        for (int i = 0, j = 0; i < numTraitPairs;
             i++, j += 2) {
            const REMLSummary::Estimate& trait1 =
                input.heritability[input.bivariate->trait1[i]];
            report << input.heritabilityNames[j] << "\t" << trait1.estimate << "\t"
                   << std::sqrt(trait1.samplingVariance) << std::endl;
            const REMLSummary::Estimate& trait2 =
                input.heritability[input.bivariate->trait2[i]];
            report << input.heritabilityNames[j + 1] << "\t" << trait2.estimate
                   << "\t" << std::sqrt(trait2.samplingVariance) << std::endl;
        }
    } else {
        report << "Vp\t" << input.phenotypicVariance.trait1.estimate << "\t"
               << std::sqrt(input.phenotypicVariance.trait1.samplingVariance) << std::endl;
        for (std::size_t i = 0; i < input.heritability.size(); i++) {
            report << input.heritabilityNames[i] << "\t"
                   << input.heritability[i].estimate << "\t"
                   << std::sqrt(input.heritability[i].samplingVariance) << std::endl;
        }
        if (componentCount > 2) {
            report << "\nSum of V(G)/Vp\t" << sumHsq.estimate << "\t"
                   << std::sqrt(sumHsq.samplingVariance) << std::endl;
        }
    }

    if (active(input.trait1)) {
        report << "The estimate of variance explained on the observed scale is transformed to that on the underlying scale:"
               << std::endl;
        if (bivariate) {
            report << "(Proportion of cases in the sample = "
                   << input.trait1.caseProportion
                   << "; User-specified disease prevalence = "
                   << input.trait1.prevalence << " for disease 1 and = "
                   << input.trait2.prevalence << " for disease 2)" << std::endl;
            const int numTraitPairs = static_cast<int>(input.bivariate->trait1.size()) - 1;
            for (int i = 0, j = 0;
                 i < numTraitPairs;
                 i++, j += 2) {
                const REMLSummary::Estimate& trait1 =
                    input.heritability[input.bivariate->trait1[i]];
                report << input.heritabilityNames[j] << "_L\t"
                       << LiabilityScale::transformHeritability(
                              input.trait1.caseProportion,
                              input.trait1.prevalence, trait1.estimate)
                       << "\t"
                       << LiabilityScale::transformHeritability(
                              input.trait1.caseProportion,
                              input.trait1.prevalence,
                              std::sqrt(trait1.samplingVariance))
                       << std::endl;
                const REMLSummary::Estimate& trait2 =
                    input.heritability[input.bivariate->trait2[i]];
                report << input.heritabilityNames[j + 1] << "_L\t"
                       << LiabilityScale::transformHeritability(
                              input.trait2.caseProportion,
                              input.trait2.prevalence, trait2.estimate)
                       << "\t"
                       << LiabilityScale::transformHeritability(
                              input.trait2.caseProportion,
                              input.trait2.prevalence,
                              std::sqrt(trait2.samplingVariance))
                       << std::endl;
            }
        } else {
            report << "(Proportion of cases in the sample = "
                   << input.trait1.caseProportion
                   << "; User-specified disease prevalence = "
                   << input.trait1.prevalence << ")" << std::endl;
            for (std::size_t i = 0; i < input.heritability.size(); i++) {
                report << input.heritabilityNames[i] << "_L\t"
                       << LiabilityScale::transformHeritability(
                              input.trait1.caseProportion,
                              input.trait1.prevalence,
                              input.heritability[i].estimate)
                       << "\t"
                       << LiabilityScale::transformHeritability(
                              input.trait1.caseProportion,
                              input.trait1.prevalence,
                              std::sqrt(input.heritability[i].samplingVariance))
                       << std::endl;
            }
            if (componentCount > 2) {
                report << "\nSum of V(G)_L/Vp\t"
                       << LiabilityScale::transformHeritability(
                              input.trait1.caseProportion,
                              input.trait1.prevalence, sumHsq.estimate)
                       << "\t"
                       << LiabilityScale::transformHeritability(
                              input.trait1.caseProportion,
                              input.trait1.prevalence,
                              std::sqrt(sumHsq.samplingVariance))
                       << std::endl;
            }
        }
    }

    if (bivariate) {
        for (std::size_t i = 0; i < correlationNames.size(); i++) {
            report << correlationNames[i] << "\t" << correlation[i] << "\t"
                   << std::sqrt(correlationVariance[i]) << std::endl;
        }
    }
    report << "logL\t" << std::setprecision(3) << input.logLikelihood << std::endl;
    if (input.reducedModel.has_value()) {
        report << "logL0\t" << std::setprecision(3)
               << input.reducedModel->logLikelihood << std::endl;
        report << "LRT\t" << std::setprecision(3) << input.likelihoodRatio
               << std::endl;
        report << "df\t" << std::setprecision(1)
               << input.reducedModel->degreesOfFreedom << std::endl;
        report << "Pval\t" << std::scientific << std::setprecision(4)
               << halfChiSquareUpper(input.reducedModel->degreesOfFreedom,
                                     input.likelihoodRatio)
               << std::fixed << std::endl;
    }
    if (input.fixedCorrelationModel.has_value()) {
        report << "logL0\t" << std::setprecision(3)
               << input.fixedCorrelationModel->logLikelihood
               << " (when rG fixed at ";
        const int numFixedCorrelations = static_cast<int>(input.fixedCorrelationModel->values.size()) - 1;
        for (int i = 0; i < numFixedCorrelations; i++) {
            report << input.fixedCorrelationModel->values[i] << "\t";
        }
        report << input.fixedCorrelationModel
                      ->values[input.fixedCorrelationModel->values.size() - 1]
               << ")" << std::endl;
        report << "LRT\t" << std::setprecision(3) << input.likelihoodRatio
               << std::endl;
        report << "df\t" << std::setprecision(1)
               << input.fixedCorrelationModel->values.size() << std::endl;
        report << "Pval\t" << std::scientific << std::setprecision(4)
               << halfChiSquareUpper(
                      input.fixedCorrelationModel->values.size(),
                      input.likelihoodRatio)
               << std::fixed << " (one-tailed test)" << std::endl;
    }
    report << "n\t" << input.sampleCount << std::endl;
    if (input.estimateFixedEffects) {
        report << "\nFix_eff\tSE" << std::endl;
        const int numFixedEffects = static_cast<int>(input.fixedEffectCovariance.rows());
        for (int i = 0; i < numFixedEffects; i++) {
            report << std::setprecision(6) << input.fixedEffects[i] << "\t"
                   << std::sqrt(input.fixedEffectCovariance(i, i)) << std::endl;
        }
    }

    LOGGER << "\nSummary result of REML analysis has been saved in the file [" +
                  reportFile + "]."
           << std::endl;
}

template void REMLReport::write<float>(const Input<float>&);
template void REMLReport::write<double>(const Input<double>&);
