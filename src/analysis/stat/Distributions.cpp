#include "analysis/stat/Distributions.h"

#include "analysis/stat/StatLib.h"

#include "infra/CommFunc.h"
#include "infra/Logger.h"

#include <Eigen/Dense>
#include <dcdflib.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace {

double logGamma(double xx) {
    int j;
    double gamma_arg, shifted_arg, log_term, ser;
    static const double cof[6] = {76.18009172947146, -86.50532032941677,
                                  24.01409824083091, -1.231739572450155, 0.1208650973866179e-2,
                                  -0.5395239384953e-5};

    shifted_arg = gamma_arg = xx;
    log_term = gamma_arg + 5.5;
    log_term -= (gamma_arg + 0.5) * std::log(log_term);
    ser = 1.000000000190015;
    for (j = 0; j < 6; j++) ser += cof[j] / ++shifted_arg;
    return -log_term + std::log(2.5066282746310005 * ser / gamma_arg);
}

double betaContinuedFraction(double alpha, double beta, double value) {
    const int MAXIT = 300;
    const double Eps = 1.0e-08;
    const double FPMIN = std::numeric_limits<double>::min() / std::numeric_limits<double>::epsilon();
    const double qab = alpha + beta;
    const double qap = alpha + 1.0;
    const double qam = alpha - 1.0;
    double numerator = 1.0;
    double denominator = 1.0 - qab * value / qap;
    if (CommFunc::Abs(denominator) < FPMIN) denominator = FPMIN;
    denominator = 1.0 / denominator;
    double result = denominator;

    for (int iteration = 1; iteration <= MAXIT; iteration++) {
        const int m2 = 2 * iteration;
        double term = iteration * (beta - iteration) * value / ((qam + m2) * (alpha + m2));
        denominator = 1.0 + term * denominator;
        if (CommFunc::Abs(denominator) < FPMIN) denominator = FPMIN;
        numerator = 1.0 + term / numerator;
        if (CommFunc::Abs(numerator) < FPMIN) numerator = FPMIN;
        denominator = 1.0 / denominator;
        result *= denominator * numerator;
        term = -(alpha + iteration) * (qab + iteration) * value / ((alpha + m2) * (qap + m2));
        denominator = 1.0 + term * denominator;
        if (CommFunc::Abs(denominator) < FPMIN) denominator = FPMIN;
        numerator = 1.0 + term / numerator;
        if (CommFunc::Abs(numerator) < FPMIN) numerator = FPMIN;
        denominator = 1.0 / denominator;
        const double del = denominator * numerator;
        result *= del;
        if (CommFunc::Abs(del - 1.0) <= Eps) break;
    }
    return result;
}

void gammaSeries(double& gamser, const double shape, const double value, double& gln) {
    const int ITMAX = 500;
    const double Eps = 1.0e-08;
    int iteration;
    double sum, del, shape_step;

    gln = logGamma(shape);
    if (value <= 0.0) {
        if (value < 0.0) LOGGER.e(0, "x is less than 0 in routine gser");
        gamser = 0.0;
        return;
    }

    shape_step = shape;
    del = sum = 1.0 / shape;
    for (iteration = 0; iteration < ITMAX; iteration++) {
        ++shape_step;
        del *= value / shape_step;
        sum += del;
        if (CommFunc::Abs(del) < CommFunc::Abs(sum) * Eps) {
            gamser = sum * std::exp(-value + shape * std::log(value) - gln);
            return;
        }
    }
    LOGGER.e(0, "a is too large, and ITMAX is too small in routine gser");
}

void gammaContinuedFraction(double& gammcf, const double shape, const double value, double& gln) {
    const int ITMAX = 100;
    const double EPS = std::numeric_limits<double>::epsilon();
    const double FPMIN = std::numeric_limits<double>::min() / EPS;
    int i;
    double term, denominator_term, numerator, denominator, del, result;

    gln = logGamma(shape);
    denominator_term = value + 1.0 - shape;
    numerator = 1.0 / FPMIN;
    denominator = 1.0 / denominator_term;
    result = denominator;
    for (i = 1; i <= ITMAX; i++) {
        term = -i * (i - shape);
        denominator_term += 2.0;
        denominator = term * denominator + denominator_term;
        if (CommFunc::Abs(denominator) < FPMIN) denominator = FPMIN;
        numerator = denominator_term + term / numerator;
        if (CommFunc::Abs(numerator) < FPMIN) numerator = FPMIN;
        denominator = 1.0 / denominator;
        del = denominator * numerator;
        result *= del;
        if (CommFunc::Abs(del - 1.0) <= EPS) break;
    }
    if (i > ITMAX) LOGGER.e(0, "a is too large, and ITMAX is too small in gcf");
    gammcf = std::exp(-value + shape * std::log(value) - gln) * result;
}

double gammaP(const double shape, const double value) {
    double gamser, gammcf, gln;

    if (value < 0.0 || shape <= 0.0) LOGGER.e(0, "invalid arguments in routine gammp");

    if (value < shape + 1.0) {
        gammaSeries(gamser, shape, value, gln);
        return gamser;
    }
    gammaContinuedFraction(gammcf, shape, value, gln);
    return 1.0 - gammcf;
}

double normalUpper(double value) {
    double z_score = value > 0 ? -value : value;
    const double sqrt2pi = 2.50662827463;
    const double t0 = 1 / (1 + 0.2316419 * std::fabs(z_score));
    const double z1 = std::exp(-0.5 * z_score * z_score) / sqrt2pi;
    const double p0 = z1 * t0 * (0.31938153 + t0 * (-0.356563782 + t0 * (1.781477937 + t0 * (-1.821255978 + 1.330274429 * t0))));
    return value >= 0 ? p0 : 1.0 - p0;
}

double cumulant(double zeta, Eigen::VectorXd& lambda) {
    return -0.5 * (1.0 - 2.0 * zeta * lambda.array()).log().sum();
}

double cumulantFirst(double zeta, Eigen::VectorXd& lambda) {
    return (lambda.array() / (1.0 - 2.0 * zeta * lambda.array())).sum();
}

double cumulantSecond(double zeta, Eigen::VectorXd& lambda) {
    return 2.0 * (lambda.array().square() /
                  (1.0 - 2.0 * zeta * lambda.array()).array().square())
                     .sum();
}

double cumulantFirstMinus(double zeta, Eigen::VectorXd& lambda, double value) {
    return cumulantFirst(zeta, lambda) - value;
}

double brentCumulantRoot(Eigen::VectorXd& lambda, double value, double lowerLimit,
                         double upperLimit, double errorTol) {
    double lower = lowerLimit;
    double upper = upperLimit;
    double previous = 0;
    double previous_previous = 1.7976931348623157E+308;

    double fa = cumulantFirstMinus(lower, lambda, value);
    double fb = cumulantFirstMinus(upper, lambda, value);
    double fc = 0;
    double trial = 0;
    double fs = 0;

    if (fa * fb >= 0) return fa < fb ? lower : upper;

    if (std::fabs(fa) < std::fabs(fb)) {
        std::swap(lower, upper);
        std::swap(fa, fb);
    }

    previous = lower;
    fc = fa;
    bool mflag = true;
    int i = 0;

    while (!(fb == 0) && std::fabs(lower - upper) > errorTol) {
        if (fa != fc && fb != fc) {
            trial = lower * fb * fc / (fa - fb) / (fa - fc) +
                    upper * fa * fc / (fb - fa) / (fb - fc) +
                    previous * fa * fb / (fc - fa) / (fc - fb);
        } else {
            trial = upper - fb * (upper - lower) / (fb - fa);
        }

        const double midpoint = (3 * lower + upper) / 4;
        if ((!(((trial > midpoint) && (trial < upper)) || ((trial < midpoint) && (trial > upper)))) ||
            (mflag && std::fabs(trial - upper) >= std::fabs(upper - previous) / 2) ||
            (!mflag && std::fabs(trial - upper) >= std::fabs(previous - previous_previous) / 2)) {
            trial = (lower + upper) / 2;
            mflag = true;
        } else if ((mflag && std::fabs(upper - previous) < errorTol) ||
                   (!mflag && std::fabs(previous - previous_previous) < errorTol)) {
            trial = (lower + upper) / 2;
            mflag = true;
        } else {
            mflag = false;
        }
        fs = cumulantFirstMinus(trial, lambda, value);
        previous_previous = previous;
        previous = upper;
        fc = fb;
        if (fa * fs < 0) {
            upper = trial;
            fb = fs;
        } else {
            lower = trial;
            fa = fs;
        }

        if (std::fabs(fa) < std::fabs(fb)) {
            std::swap(lower, upper);
            std::swap(fa, fb);
        }
        i++;
        if (i > 1000) return upperLimit + 10;
    }
    return upper;
}

double saddlepointUpper(double value, Eigen::VectorXd lambda) {
    const double max_rate = lambda.maxCoeff();
    if (max_rate <= 0.0) return 2.0;
    lambda = lambda.array() / max_rate;
    value = value / max_rate;

    double lmin;
    const double min_rate = lambda.minCoeff();
    if (min_rate < 0.0) lmin = 0.499995 / min_rate;
    else if (value > lambda.sum()) lmin = -0.01;
    else lmin = -0.5 * static_cast<double>(lambda.size()) / value;
    const double lmax = 0.499995 / lambda.maxCoeff();

    const double hatzeta = brentCumulantRoot(lambda, value, lmin, lmax, 1e-08);
    if (hatzeta > lmax + 9) return 2.0;
    const double sign = hatzeta < 0.0 ? -1.0 : 1.0;
    const double root_term = sign * std::sqrt(2 * (hatzeta * value - cumulant(hatzeta, lambda)));
    const double second_term = hatzeta * std::sqrt(cumulantSecond(hatzeta, lambda));

    if (std::fabs(hatzeta) < 1e-04) return 2.0;
    return normalUpper(root_term + std::log(second_term / root_term) / root_term);
}

double momentUpper(double value, const Eigen::VectorXd& lambda) {
    const double sum = lambda.sum();
    if (CommFunc::FloatEqual(sum, 0.0)) return 2.0;

    const double squareSum = lambda.dot(lambda);
    const double scale = squareSum / sum;
    const double degrees_of_freedom = sum * sum / squareSum;
    return Distributions::chiSquareUpperSentinel(value / scale, degrees_of_freedom);
}

} // namespace

namespace Distributions {

double incompleteBeta(double alpha, double beta, double value) {
    if (value < 0.0 || value > 1.0) LOGGER.e(0, "bad x in routine betai!");

    double bt = 0.0;
    if (value != 0.0 && value != 1.0) {
        bt = std::exp(logGamma(alpha + beta) - logGamma(alpha) - logGamma(beta) +
                      alpha * std::log(value) + beta * std::log(1.0 - value));
    }
    if (value < (alpha + 1.0) / (alpha + beta + 2.0)) return bt * betaContinuedFraction(alpha, beta, value) / alpha;
    return 1.0 - bt * betaContinuedFraction(beta, alpha, 1.0 - value) / beta;
}

double studentT(double df, double tValue, bool twoTail) {
    const double p_value = incompleteBeta(df * 0.5, 0.5, df / (df + tValue * tValue));
    return twoTail ? p_value : p_value * 0.5;
}

double chiSquareUpper(double df, double chiSquare) {
    return 1 - gammaP(df * 0.5, chiSquare * 0.5);
}

double chiSquareUpperSentinel(double value, double df) {
    if (value < 0 || !std::isfinite(df) || df <= 0) return -9;
    if (std::isinf(value)) return 0.0;
    return StatLib::pchisq(value, df);
}

double chiSquareQuantile(double probability, double df) {
    if (std::isnan(probability) || probability <= 0) return -9;
    if (probability >= 1) return 0;
    if (df == 1) return StatLib::qchisqd1(probability);

    double quantile;
    double upper_probability = 1 - probability;
    int st = 0;
    int which = 2;
    double bnd = 1;
    cdfchi(&which, &upper_probability, &probability, &quantile, &df, &st, &bnd);
    if (st != 0) return -9;
    return quantile;
}

std::vector<double> benjaminiHochberg(const std::vector<double>& pValues) {
    const int num_pvalues = pValues.size();
    double minValue = 1.0;
    std::vector<double> fdr(num_pvalues);
    std::vector<std::pair<double, int>> sorted(num_pvalues);

    for (int i = 0; i < num_pvalues; i++) sorted[i] = std::make_pair(pValues[i], i);
    std::stable_sort(sorted.begin(), sorted.end(), [](const auto& left, const auto& right) {
        return left.first > right.first;
    });

    for (int i = 0; i < num_pvalues; i++) {
        const double adjusted = static_cast<double>(num_pvalues) / (num_pvalues - i) * sorted[i].first;
        if (adjusted < minValue) minValue = adjusted;
        fdr[sorted[i].second] = CommFunc::Min(1.0, minValue);
    }
    return fdr;
}

double weightedChiSquareUpper(double value, const Eigen::VectorXd& lambda) {
    double pValue = saddlepointUpper(value, lambda);
    if (pValue > 1.0) pValue = momentUpper(value, lambda);
    return pValue;
}

} // namespace Distributions
