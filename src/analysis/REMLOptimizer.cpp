// Must precede Eigen so that the norm products use the same MKL backend as the
// legacy translation units that included gcta.h.
#include "infra/cpu.h"

#include "analysis/REMLOptimizer.h"

#include "analysis/BivariateREML.h"
#include "analysis/REMLConstraints.h"
#include "analysis/REMLInformation.h"
#include "analysis/REMLInversion.h"
#include "analysis/REMLUpdates.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

namespace {

// Legacy calcu_Hi: compute the Fisher information and invert it in place. The
// live flag is never cleared, and a failed inversion only warns when the
// caller asked to force convergence.
template<typename Scalar, typename Components>
void updateInformation(const REMLOptimizer::Matrix<Scalar> &projection,
                       const std::vector<Components> &components,
                       const std::vector<int> &componentIndices,
                       const REMLOptimizer::UnivariateOptions &options,
                       REMLOptimizer::Matrix<Scalar> &information,
                       bool &informationNotInvertible) {
    REMLInformation::fisherInformation(projection, components, componentIndices, information);
    if(!REMLInformation::invert(information, options.inversion.method)) {
        if(options.forceConverge) {
            LOGGER << "Warning: the information matrix is not invertible." << endl;
            informationNotInvertible = true;
        } else {
            LOGGER.e(0, "the information matrix is not invertible.");
        }
    }
}

// The legacy univariate and bivariate loops differ only in the component
// storage, the V inversion, and the constraints. Both drivers share this
// iteration so that their state transitions cannot drift apart.
template<typename Scalar, typename Input>
REMLOptimizer::UnivariateResult runIteration(
    const Input &input, const REMLOptimizer::UnivariateOptions &options,
    REMLOptimizer::Matrix<Scalar> &inverseV, REMLOptimizer::Matrix<Scalar> &projection,
    REMLOptimizer::Matrix<Scalar> &inverseVX,
    REMLOptimizer::Matrix<Scalar> &inverseXtVX,
    REMLOptimizer::Matrix<Scalar> &information, REMLOptimizer::Vector<Scalar> &Py,
    REMLOptimizer::Vector<Scalar> &variance,
    const REMLOptimizer::BivariateInput<Scalar> *bivariate) {
    constexpr bool sparseComponents =
        std::is_same<Input, REMLOptimizer::BivariateInput<Scalar>>::value;
    const std::vector<std::string> methodNames = {"AI-REML", "Fisher-scoring REML", "EM-REML"};
    const std::vector<int> &componentIndices = input.componentIndices;
    const REMLOptimizer::Matrix<Scalar> &covariates = input.covariates;
    const REMLOptimizer::Vector<Scalar> &phenotype = input.phenotype;
    const std::vector<std::string> &variableNames = input.variableNames;
    const int sampleCount = static_cast<int>(phenotype.size());
    const int componentCount = static_cast<int>(componentIndices.size());

    int constraintCount = 0;
    int iteration = 0;
    const int originalMethod = options.method;
    int method = options.method;
    double logdet = 0.0;
    double logdetCovariates = 0.0;
    double previousLogLikelihood = -1e20;
    double logLikelihood = -1e20;
    double dlogL = 1000.0;
    REMLOptimizer::Vector<Scalar> previousPreviousVariance(variance);
    REMLOptimizer::Vector<Scalar> previousVariance(variance);
    const REMLOptimizer::Vector<Scalar> initialVariance(variance);
    bool converged = false;
    bool informationNotInvertible = options.informationNotInvertible;

    for(iteration = 0; iteration < options.maxIterations; iteration++) {
        if constexpr(sparseComponents) {
            if(bivariate->fixedCorrelation) {
                BivariateREML::updateFixedCorrelationComponents(
                    previousVariance, bivariate->layout, bivariate->originalLayout,
                    bivariate->fixedCorrelationValues, bivariate->originalComponents,
                    bivariate->components);
            }
        }
        if(iteration == 0) {
            previousVariance = initialVariance;
            if(input.priorVariance) {
                if(options.fixedVariance) {
                    LOGGER << "Variance components are fixed at: " << variance.transpose() << endl;
                } else {
                    LOGGER << "Prior values of variance components: " << variance.transpose() << endl;
                }
            } else {
                method = 2;
                LOGGER << "Calculating prior values of variance components by EM-REML ..." << endl;
            }
        }
        if(iteration == 1) {
            method = originalMethod;
            LOGGER << "Running " << methodNames[method] << " algorithm ..." << "\nIter.\tlogL\t";
            for(int i = 0; i < componentCount; i++) {
                LOGGER << variableNames[componentIndices[i]] << "\t";
            }
            LOGGER << endl;
        }

        // The legacy ts/tp pairs only fill the unused local timing variables, so
        // they produce output only if a matching ts is missing; keep the pairs.
        LOGGER.ts("DBGtime");
        if constexpr(sparseComponents) {
            // The bivariate inversion carries its own live method state and
            // always continues, as calcu_Vi_bivar did.
            BivariateREML::invertV(input.components, componentIndices, sampleCount,
                                   previousVariance, inverseV, logdet,
                                   bivariate->vInverseMethod);
        } else {
            if(!REMLInversion::invertV(input.components, componentIndices, sampleCount,
                                       previousVariance, options.inversion, inverseV,
                                       logdet)) {
                LOGGER << "Warning: V matrix is not positive-definite.\n";
                variance = previousPreviousVariance;
                if(!REMLInversion::invertV(input.components, componentIndices, sampleCount,
                                           variance, options.inversion, inverseV, logdet)) {
                    LOGGER.e(0, "V matrix is not positive-definite.");
                }
                // The legacy rollback reuses the projection from before this
                // attempt, so P is not recomputed here.
                updateInformation(projection, input.components, componentIndices, options,
                                  information, informationNotInvertible);
                information = static_cast<Scalar>(2) * information;
                break;
            }
        }
        LOGGER.tp("DBGtime");

        LOGGER.ts("DBGtime");
        logdetCovariates = REMLInversion::invertP(inverseV, covariates, options.inversion,
                                                  inverseVX, inverseXtVX, projection);
        LOGGER.tp("DBGtime");

        LOGGER.ts("DBGtime");
        if(method == 0) {
            const bool inverted = REMLUpdates::averageInformation(
                projection, phenotype, input.components, componentIndices,
                previousVariance, dlogL, options.inversion.method, information, Py,
                variance);
            if(!inverted) {
                if(options.forceConverge) {
                    LOGGER << "Warning: the information matrix is not invertible." << endl;
                    informationNotInvertible = true;
                } else {
                    LOGGER.e(0, "the information matrix is not invertible.");
                }
            }
        } else if(method == 1) {
            // Legacy reml_equation recomputes and inverts Hi, then returns
            // without a Fisher update or Hi doubling when the flag is set.
            updateInformation(projection, input.components, componentIndices, options,
                              information, informationNotInvertible);
            if(!informationNotInvertible) {
                REMLUpdates::fisherScoring(projection, phenotype, input.components,
                                           componentIndices, information, Py, variance);
                information = static_cast<Scalar>(2) * information;
            }
        } else if(method == 2) {
            REMLUpdates::expectationMaximization(
                projection, phenotype, input.components, componentIndices,
                previousVariance, sampleCount, Py, variance);
        }
        LOGGER.tp("DBGtime");

        logLikelihood = REMLOptimizer::restrictedLogLikelihood(logdetCovariates, logdet,
            static_cast<double>((phenotype.transpose() * Py)(0, 0)));

        if(options.forceConverge && informationNotInvertible) break;

        if(!input.noConstraint) {
            if constexpr(sparseComponents) {
                constraintCount = REMLConstraints::constrainBivariate(
                    variance, bivariate->layout.trait1, bivariate->layout.trait2,
                    input.phenotypicVariance);
            } else {
                constraintCount = REMLConstraints::constrainUnivariate(
                    variance, input.phenotypicVariance);
            }
        }
        if constexpr(sparseComponents) {
            // The correlation constraint is independent of --reml-no-constrain;
            // --reml-bivar-no-constrain alone disables it.
            if(!bivariate->noCorrelationConstraint) {
                BivariateREML::constrainCorrelation(
                    variance, bivariate->layout, bivariate->ignoreResidualCovariance,
                    options.inversion.diagonalMultiplier);
            }
        }
        if(iteration > 0) {
            LOGGER << iteration << "\t" << std::fixed << LOGGER.setprecision(2)
                   << logLikelihood << "\t";
            for(int i = 0; i < componentCount; i++) {
                LOGGER << LOGGER.setprecision(5) << variance[i] << "\t";
            }
            if(constraintCount > 0) {
                LOGGER << "(" << constraintCount << " component(s) constrained)" << endl;
            } else {
                LOGGER << endl;
            }
        } else {
            if(!input.priorVariance) {
                LOGGER << "Updated prior values: " << variance.transpose() << endl;
            }
            LOGGER << "logL: " << logLikelihood << endl;
        }

        if(options.fixedVariance) {
            variance = previousVariance;
            break;
        }
        if(constraintCount * 2 > componentCount) {
            if(options.allowConstrainedRun) {
                LOGGER.w(0, "more than half of the variance components are constrained.");
            } else {
                LOGGER.e(0, "analysis stopped because more than half of the variance components are constrained. The result would be unreliable.\n You may have a try of the option --reml-no-constrain.");
            }
        }
        if((options.forceConverge || options.noConverge)
           && previousLogLikelihood > logLikelihood) {
            variance = previousVariance;
            updateInformation(projection, input.components, componentIndices, options,
                              information, informationNotInvertible);
            information = static_cast<Scalar>(2) * information;
            break;
        }

        dlogL = logLikelihood - previousLogLikelihood;
        if(REMLOptimizer::hasConverged(variance, previousVariance, dlogL)) {
            converged = true;
            if(method == 2) {
                updateInformation(projection, input.components, componentIndices, options,
                                  information, informationNotInvertible);
                information = static_cast<Scalar>(2) * information;
            }
            break;
        }
        previousPreviousVariance = previousVariance;
        previousVariance = variance;
        previousLogLikelihood = logLikelihood;
    }

    if(options.fixedVariance) {
        LOGGER << "Warning: the model is evaluated at fixed variance components. The (log-)likelihood might not be maximised." <<endl;
    } else {
        if(converged) {
            LOGGER << "Log-likelihood ratio converged." << endl;
        } else {
            if(options.forceConverge || options.noConverge) {
                LOGGER << "Warning: Log-likelihood not converged. Results are not reliable." <<endl;
            } else if(iteration == options.maxIterations) {
                std::stringstream errmsg;
                errmsg << "Log-likelihood not converged (stop after " << options.maxIterations
                       << " iteractions). \nYou can specify the option --reml-maxit to allow for more iterations." << endl;
                if(options.maxIterations > 1) LOGGER.e(0, errmsg.str());
            }
        }
    }

    REMLOptimizer::UnivariateResult result;
    result.logLikelihood = logLikelihood;
    result.method = method;
    result.informationNotInvertible = informationNotInvertible;
    return result;
}

}

double REMLOptimizer::restrictedLogLikelihood(double logdetCovariates,
                                              double logdetVariance,
                                              double projectedPhenotype) {
    return -0.5 * (logdetCovariates + logdetVariance + projectedPhenotype);
}

double REMLOptimizer::nonnegativeLikelihoodRatio(double fullLogLikelihood,
                                                 double reducedLogLikelihood) {
    double likelihoodRatio = 2.0 * (fullLogLikelihood - reducedLogLikelihood);
    if(likelihoodRatio < 0.0) likelihoodRatio = 0.0;
    return likelihoodRatio;
}

template<typename Scalar>
bool REMLOptimizer::hasConverged(const Vector<Scalar> &current,
                                 const Vector<Scalar> &previous,
                                 double dlogL) {
    return (current - previous).squaredNorm() / current.squaredNorm() < 1e-8
        && (std::fabs(dlogL) < 1e-4 || (std::fabs(dlogL) < 1e-2 && dlogL < 0));
}

template<typename Scalar>
REMLOptimizer::UnivariateResult REMLOptimizer::runUnivariate(
    const UnivariateInput<Scalar> &input, const UnivariateOptions &options,
    Matrix<Scalar> &inverseV, Matrix<Scalar> &projection,
    Matrix<Scalar> &inverseVX, Matrix<Scalar> &inverseXtVX,
    Matrix<Scalar> &information, Vector<Scalar> &Py, Vector<Scalar> &variance) {
    return runIteration<Scalar>(input, options, inverseV, projection, inverseVX,
                                inverseXtVX, information, Py, variance, nullptr);
}

template<typename Scalar>
REMLOptimizer::UnivariateResult REMLOptimizer::runBivariate(
    const BivariateInput<Scalar> &input, const UnivariateOptions &options,
    Matrix<Scalar> &inverseV, Matrix<Scalar> &projection,
    Matrix<Scalar> &inverseVX, Matrix<Scalar> &inverseXtVX,
    Matrix<Scalar> &information, Vector<Scalar> &Py, Vector<Scalar> &variance) {
    return runIteration<Scalar>(input, options, inverseV, projection, inverseVX,
                                inverseXtVX, information, Py, variance, &input);
}

template bool REMLOptimizer::hasConverged<float>(const Vector<float> &,
    const Vector<float> &, double);
template bool REMLOptimizer::hasConverged<double>(const Vector<double> &,
    const Vector<double> &, double);

template REMLOptimizer::UnivariateResult REMLOptimizer::runUnivariate<float>(
    const UnivariateInput<float> &, const UnivariateOptions &, Matrix<float> &,
    Matrix<float> &, Matrix<float> &, Matrix<float> &, Matrix<float> &,
    Vector<float> &, Vector<float> &);
template REMLOptimizer::UnivariateResult REMLOptimizer::runUnivariate<double>(
    const UnivariateInput<double> &, const UnivariateOptions &, Matrix<double> &,
    Matrix<double> &, Matrix<double> &, Matrix<double> &, Matrix<double> &,
    Vector<double> &, Vector<double> &);

template REMLOptimizer::UnivariateResult REMLOptimizer::runBivariate<float>(
    const BivariateInput<float> &, const UnivariateOptions &, Matrix<float> &,
    Matrix<float> &, Matrix<float> &, Matrix<float> &, Matrix<float> &,
    Vector<float> &, Vector<float> &);
template REMLOptimizer::UnivariateResult REMLOptimizer::runBivariate<double>(
    const BivariateInput<double> &, const UnivariateOptions &, Matrix<double> &,
    Matrix<double> &, Matrix<double> &, Matrix<double> &, Matrix<double> &,
    Vector<double> &, Vector<double> &);
