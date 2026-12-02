#include "analysis/LiabilityScale.h"

#include <cmath>

namespace {

double quantileStep(double x, double y) {
    return (y + 0.5 * x * std::pow(y, 2) + (2 * std::pow(x, 2) + 1) * std::pow(y, 3) / 6 + (6 * std::pow(x, 3) + 7 * x) * std::pow(y, 4) / 12);
}

} // namespace

double LiabilityScale::normalUpper(double x) {
    double z = 0.0;
    if (x > 0) z = -1.0 * x;
    else z = x;
    double sqrt2pi = 2.50662827463;
    double t0, z1, p0;
    t0 = 1 / (1 + 0.2316419 * std::fabs(z));
    z1 = std::exp(-0.5 * z * z) / sqrt2pi;
    p0 = z1 * t0 * (0.31938153 + t0 * (-0.356563782 + t0 * (1.781477937 + t0 * (-1.821255978 + 1.330274429 * t0))));
    return x >= 0 ? p0 : 1.0 - p0;
}

double LiabilityScale::normalDensity(double x) {
    return (0.39894228 * std::exp(-0.5 * std::pow(x, 2)));
}

double LiabilityScale::normalQuantile(double p, bool upper) {
    double x = 0;
    if (upper) p = 1 - p;
    for (int i = 0; i < 4; i++) x = x + quantileStep(x, (normalUpper(x) - p) / normalDensity(x));
    return (x);
}

double LiabilityScale::transformHeritability(double P, double K, double hsq) {
    double t = normalQuantile(1.0 - K);
    double z = normalDensity(t);
    double C = (K * (1 - K) / (z * z)) * (K * (1 - K) / (P * (1 - P)));
    return (hsq * C);
}
