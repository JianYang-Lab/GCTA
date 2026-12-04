#include "analysis/stat/LiabilityScale.h"

#include <cmath>

namespace {

double quantile_step(double estimate, double step) {
    return (step + 0.5 * estimate * std::pow(step, 2) + (2 * std::pow(estimate, 2) + 1) * std::pow(step, 3) / 6 + (6 * std::pow(estimate, 3) + 7 * estimate) * std::pow(step, 4) / 12);
}

} // namespace

double liability_scale::normal_upper(double value) {
    double z_score = 0.0;
    if (value > 0) z_score = -1.0 * value;
    else z_score = value;
    double sqrt2pi = 2.50662827463;
    double t0, z1, p0;
    t0 = 1 / (1 + 0.2316419 * std::fabs(z_score));
    z1 = std::exp(-0.5 * z_score * z_score) / sqrt2pi;
    p0 = z1 * t0 * (0.31938153 + t0 * (-0.356563782 + t0 * (1.781477937 + t0 * (-1.821255978 + 1.330274429 * t0))));
    return value >= 0 ? p0 : 1.0 - p0;
}

double liability_scale::normal_density(double value) {
    return (0.39894228 * std::exp(-0.5 * std::pow(value, 2)));
}

double liability_scale::normal_quantile(double probability, bool upper) {
    double quantile = 0;
    if (upper) probability = 1 - probability;
    for (int i = 0; i < 4; i++) quantile = quantile + quantile_step(quantile, (normal_upper(quantile) - probability) / normal_density(quantile));
    return (quantile);
}

double liability_scale::transform_heritability(double case_proportion, double population_prevalence, double hsq) {
    double threshold = normal_quantile(1.0 - population_prevalence);
    double density = normal_density(threshold);
    double scale_factor = (population_prevalence * (1 - population_prevalence) / (density * density)) * (population_prevalence * (1 - population_prevalence) / (case_proportion * (1 - case_proportion)));
    return (hsq * scale_factor);
}
