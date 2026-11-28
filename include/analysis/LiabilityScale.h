#ifndef LIABILITY_SCALE_H
#define LIABILITY_SCALE_H

namespace LiabilityScale {
    // Upper-tail standard normal probability from the legacy approximation.
    double normalUpper(double x);

    // Standard normal density from the legacy approximation.
    double normalDensity(double x);

    // Standard normal quantile from the legacy Newton approximation.
    // With upper=true, p is the lower-tail probability; with upper=false it is
    // the upper-tail probability.
    double normalQuantile(double p, bool upper = true);

    // Observed-scale heritability to liability scale, given the sample
    // case proportion P and the population prevalence K.
    double transformHeritability(double P, double K, double hsq);
}

#endif
