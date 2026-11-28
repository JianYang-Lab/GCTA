// Must precede Eigen so that the norm products use the same MKL backend as the
// legacy translation units that included gcta.h.
#include "infra/cpu.h"

#include "analysis/REMLOptimizer.h"

#include <Eigen/Dense>

#include <cmath>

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

template bool REMLOptimizer::hasConverged<float>(const Vector<float> &,
    const Vector<float> &, double);
template bool REMLOptimizer::hasConverged<double>(const Vector<double> &,
    const Vector<double> &, double);
