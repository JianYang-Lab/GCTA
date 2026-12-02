#include "analysis/REMLReport.h"

#include "analysis/BivariateREML.h"
#include "analysis/Distributions.h"
#include "analysis/LiabilityScale.h"
#include "analysis/REMLSummary.h"

#include "infra/Logger.h"

#include <cmath>
#include <fstream>
#include <iomanip>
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
    const int componentCount = static_cast<int>(input.varianceComponents.size());
    const bool bivariate = input.bivariate.has_value();

    REMLSummary::Estimate sumHsq;
    if (!bivariate && componentCount > 2) {
        sumHsq = REMLSummary::calculateSumHsq(
            input.varianceComponents, input.information, input.varianceLayout,
            input.vp);
    }

    LOGGER << "\nSummary result of REML analysis:" << endl;
    LOGGER << "Source\tVariance\tSE" << std::fixed << LOGGER.setprecision(6)
           << endl;
    for (int i = 0; i < componentCount; i++) {
        LOGGER << input.variableNames[i] << "\t" << input.varianceComponents[i]
               << "\t" << std::sqrt(input.information(i, i)) << endl;
    }
    if (bivariate) {
        LOGGER << "Vp_tr1\t" << input.vp.trait1.estimate << "\t"
               << std::sqrt(input.vp.trait1.samplingVariance) << endl;
        LOGGER << "Vp_tr2\t" << input.vp.trait2.estimate << "\t"
               << std::sqrt(input.vp.trait2.samplingVariance) << endl;
        for (int i = 0, j = 0; i < static_cast<int>(input.bivariate->trait1.size()) - 1;
             i++, j += 2) {
            const REMLSummary::Estimate& trait1 =
                input.heritability[input.bivariate->trait1[i]];
            LOGGER << input.heritabilityNames[j] << "\t" << trait1.estimate << "\t"
                   << std::sqrt(trait1.samplingVariance) << endl;
            const REMLSummary::Estimate& trait2 =
                input.heritability[input.bivariate->trait2[i]];
            LOGGER << input.heritabilityNames[j + 1] << "\t" << trait2.estimate
                   << "\t" << std::sqrt(trait2.samplingVariance) << endl;
        }
    } else {
        LOGGER << "Vp\t" << input.vp.trait1.estimate << "\t"
               << std::sqrt(input.vp.trait1.samplingVariance) << endl;
        for (int i = 0; i < static_cast<int>(input.heritability.size()); i++) {
            LOGGER << input.heritabilityNames[i] << "\t"
                   << input.heritability[i].estimate << "\t"
                   << std::sqrt(input.heritability[i].samplingVariance) << endl;
        }
        if (componentCount > 2) {
            LOGGER << "\nSum of V(G)/Vp\t" << sumHsq.estimate << "\t"
                   << std::sqrt(sumHsq.samplingVariance) << endl;
        }
    }

    if (active(input.trait1) || active(input.trait2)) {
        LOGGER << "The estimate of variance explained on the observed scale is transformed to that on the underlying liability scale:"
               << endl;
        if (bivariate) {
            if (input.trait1.isCaseControl) {
                LOGGER << "Proportion of cases in the sample = "
                       << input.trait1.caseProportion
                       << " for trait #1; User-specified disease prevalence = "
                       << input.trait1.prevalence << " for trait #1" << endl;
            }
            if (input.trait2.isCaseControl) {
                LOGGER << "Proportion of cases in the sample = "
                       << input.trait2.caseProportion
                       << " for trait #2; User-specified disease prevalence = "
                       << input.trait2.prevalence << " for trait #2" << endl;
            }
            for (int i = 0, j = 0;
                 i < static_cast<int>(input.bivariate->trait1.size()) - 1;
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
                           << endl;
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
                           << endl;
                }
            }
        } else {
            LOGGER << "(Proportion of cases in the sample = "
                   << input.trait1.caseProportion
                   << "; User-specified disease prevalence = "
                   << input.trait1.prevalence << ")" << endl;
            for (int i = 0; i < static_cast<int>(input.heritability.size()); i++) {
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
                       << endl;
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
                       << endl;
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
        for (int i = 0; i < static_cast<int>(correlationNames.size()); i++) {
            LOGGER << correlationNames[i] << "\t" << correlation[i] << "\t"
                   << std::sqrt(correlationVariance[i]) << endl;
        }
    }

    if (input.printInformation) {
        LOGGER << "\nSampling variance/covariance of the estimates of variance components:"
               << endl;
        for (int i = 0; i < componentCount; i++) {
            for (int j = 0; j < componentCount; j++) {
                LOGGER << std::scientific << input.information(i, j) << "\t";
            }
            LOGGER << endl;
        }
    }

    if (input.estimateFixedEffects) {
        LOGGER << endl;
        LOGGER << "Estimate" << (input.fixedEffectCovariance.rows() > 1 ? "s" : "")
               << " of fixed effect"
               << (input.fixedEffectCovariance.rows() > 1 ? "s" : "") << ":" << endl;
        LOGGER << "\nSource\tEstimate\tSE" << endl;
        for (int i = 0; i < static_cast<int>(input.fixedEffectCovariance.rows()); i++) {
            if (i == 0) LOGGER << "mean\t";
            else LOGGER << "X_" << i + 1 << "\t";
            LOGGER << std::fixed << input.fixedEffects[i] << "\t"
                   << std::sqrt(input.fixedEffectCovariance(i, i)) << endl;
        }
    }

    if (input.estimateFixedEffectVariance) {
        LOGGER << endl;
        LOGGER << "Variance-covariance matrix of the estimated fixed effect"
               << (input.fixedEffectCovariance.rows() > 1 ? "s" : "") << ":" << endl;
        for (int i = 0; i < static_cast<int>(input.fixedEffectCovariance.rows());
             i++) {
            for (int j = 0; j < static_cast<int>(input.fixedEffectCovariance.cols());
                 j++) {
                LOGGER << std::fixed << input.fixedEffectCovariance(i, j) << "\t";
            }
            LOGGER << endl;
        }
    }

    const std::string reportFile = input.outputPrefix + ".hsq";
    std::ofstream report(reportFile.c_str());
    if (!report) LOGGER.e(0, "cannot open the file [" + reportFile + "] to write.");
    report << "Source\tVariance\tSE" << std::setiosflags(std::ios::fixed)
           << std::setprecision(6) << endl;
    for (int i = 0; i < componentCount; i++) {
        report << input.variableNames[i] << "\t" << input.varianceComponents[i]
               << "\t" << std::sqrt(input.information(i, i)) << endl;
    }
    if (bivariate) {
        report << "Vp_tr1\t" << input.vp.trait1.estimate << "\t"
               << std::sqrt(input.vp.trait1.samplingVariance) << endl;
        report << "Vp_tr2\t" << input.vp.trait2.estimate << "\t"
               << std::sqrt(input.vp.trait2.samplingVariance) << endl;
        for (int i = 0, j = 0; i < static_cast<int>(input.bivariate->trait1.size()) - 1;
             i++, j += 2) {
            const REMLSummary::Estimate& trait1 =
                input.heritability[input.bivariate->trait1[i]];
            report << input.heritabilityNames[j] << "\t" << trait1.estimate << "\t"
                   << std::sqrt(trait1.samplingVariance) << endl;
            const REMLSummary::Estimate& trait2 =
                input.heritability[input.bivariate->trait2[i]];
            report << input.heritabilityNames[j + 1] << "\t" << trait2.estimate
                   << "\t" << std::sqrt(trait2.samplingVariance) << endl;
        }
    } else {
        report << "Vp\t" << input.vp.trait1.estimate << "\t"
               << std::sqrt(input.vp.trait1.samplingVariance) << endl;
        for (int i = 0; i < static_cast<int>(input.heritability.size()); i++) {
            report << input.heritabilityNames[i] << "\t"
                   << input.heritability[i].estimate << "\t"
                   << std::sqrt(input.heritability[i].samplingVariance) << endl;
        }
        if (componentCount > 2) {
            report << "\nSum of V(G)/Vp\t" << sumHsq.estimate << "\t"
                   << std::sqrt(sumHsq.samplingVariance) << endl;
        }
    }

    if (active(input.trait1)) {
        report << "The estimate of variance explained on the observed scale is transformed to that on the underlying scale:"
               << endl;
        if (bivariate) {
            report << "(Proportion of cases in the sample = "
                   << input.trait1.caseProportion
                   << "; User-specified disease prevalence = "
                   << input.trait1.prevalence << " for disease 1 and = "
                   << input.trait2.prevalence << " for disease 2)" << endl;
            for (int i = 0, j = 0;
                 i < static_cast<int>(input.bivariate->trait1.size()) - 1;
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
                       << endl;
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
                       << endl;
            }
        } else {
            report << "(Proportion of cases in the sample = "
                   << input.trait1.caseProportion
                   << "; User-specified disease prevalence = "
                   << input.trait1.prevalence << ")" << endl;
            for (int i = 0; i < static_cast<int>(input.heritability.size()); i++) {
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
                       << endl;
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
                       << endl;
            }
        }
    }

    if (bivariate) {
        for (int i = 0; i < static_cast<int>(correlationNames.size()); i++) {
            report << correlationNames[i] << "\t" << correlation[i] << "\t"
                   << std::sqrt(correlationVariance[i]) << endl;
        }
    }
    report << "logL\t" << std::setprecision(3) << input.logLikelihood << endl;
    if (input.reducedModel.has_value()) {
        report << "logL0\t" << std::setprecision(3)
               << input.reducedModel->logLikelihood << endl;
        report << "LRT\t" << std::setprecision(3) << input.likelihoodRatio
               << endl;
        report << "df\t" << std::setprecision(1)
               << input.reducedModel->degreesOfFreedom << endl;
        report << "Pval\t" << std::scientific << std::setprecision(4)
               << halfChiSquareUpper(input.reducedModel->degreesOfFreedom,
                                     input.likelihoodRatio)
               << std::fixed << endl;
    }
    if (input.fixedCorrelationModel.has_value()) {
        report << "logL0\t" << std::setprecision(3)
               << input.fixedCorrelationModel->logLikelihood
               << " (when rG fixed at ";
        for (int i = 0;
             i < static_cast<int>(input.fixedCorrelationModel->values.size()) - 1;
             i++) {
            report << input.fixedCorrelationModel->values[i] << "\t";
        }
        report << input.fixedCorrelationModel
                      ->values[input.fixedCorrelationModel->values.size() - 1]
               << ")" << endl;
        report << "LRT\t" << std::setprecision(3) << input.likelihoodRatio
               << endl;
        report << "df\t" << std::setprecision(1)
               << input.fixedCorrelationModel->values.size() << endl;
        report << "Pval\t" << std::scientific << std::setprecision(4)
               << halfChiSquareUpper(
                      input.fixedCorrelationModel->values.size(),
                      input.likelihoodRatio)
               << std::fixed << " (one-tailed test)" << endl;
    }
    report << "n\t" << input.sampleCount << endl;
    if (input.estimateFixedEffects) {
        report << "\nFix_eff\tSE" << endl;
        for (int i = 0; i < static_cast<int>(input.fixedEffectCovariance.rows()); i++) {
            report << std::setprecision(6) << input.fixedEffects[i] << "\t"
                   << std::sqrt(input.fixedEffectCovariance(i, i)) << endl;
        }
    }

    LOGGER << "\nSummary result of REML analysis has been saved in the file [" +
                  reportFile + "]."
           << endl;
}

template void REMLReport::write<float>(const Input<float>&);
template void REMLReport::write<double>(const Input<double>&);
