#pragma once

namespace LiabilityScale {
// Upper-tail standard normal probability from the legacy approximation.
double normalUpper(double value);

// Standard normal density from the legacy approximation.
double normalDensity(double value);

// Standard normal quantile from the legacy Newton approximation.
// With upper=true, probability is the lower-tail probability; with upper=false it is
// the upper-tail probability.
double normalQuantile(double probability, bool upper = true);

// Observed-scale heritability to liability scale, given the sample
// case proportion and the population prevalence.
double transformHeritability(double case_proportion, double population_prevalence, double hsq);
} // namespace LiabilityScale
