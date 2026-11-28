#ifndef REML_OPTIMIZER_H
#define REML_OPTIMIZER_H

#include <Eigen/Dense>

namespace REMLOptimizer {
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    // The sum is evaluated left to right as (logdetCovariates + logdetVariance)
    // + projectedPhenotype; the grouping is part of the legacy result.
    double restrictedLogLikelihood(double logdetCovariates, double logdetVariance,
                                   double projectedPhenotype);

    // Twice the difference, clamped to zero only when the result is negative so
    // that an exact or signed-zero difference is preserved.
    double nonnegativeLikelihoodRatio(double fullLogLikelihood, double reducedLogLikelihood);

    // Relative change in the variance components and the log-likelihood change
    // must both satisfy their legacy strict thresholds.
    template<typename Scalar>
    bool hasConverged(const Vector<Scalar> &current, const Vector<Scalar> &previous,
                      double dlogL);

    extern template bool hasConverged<float>(const Vector<float> &, const Vector<float> &,
        double);
    extern template bool hasConverged<double>(const Vector<double> &, const Vector<double> &,
        double);
}

#endif
