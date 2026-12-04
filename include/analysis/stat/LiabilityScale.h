#pragma once

namespace liability_scale {
// Upper-tail standard normal probability from the legacy approximation.
double normal_upper(double value);

// Standard normal density from the legacy approximation.
double normal_density(double value);

// Standard normal quantile from the legacy Newton approximation.
// With upper=true, probability is the lower-tail probability; with upper=false it is
// the upper-tail probability.
double normal_quantile(double probability, bool upper = true);

// Observed-scale heritability to liability scale, given the sample
// case proportion and the population prevalence.
double transform_heritability(double case_proportion, double population_prevalence, double hsq);
} // namespace liability_scale
