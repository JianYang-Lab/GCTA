#include "analysis/stat/Distributions.h"

#include "analysis/stat/StatLib.h"

#include "infra/Logger.h"

#include <Eigen/Dense>
#include <dcdflib.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace {

double log_gamma(double xx) {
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

double beta_continued_fraction(double alpha, double beta, double value) {
    const int maxit = 300;
    const double eps = 1.0e-08;
    const double fpmin = std::numeric_limits<double>::min() / std::numeric_limits<double>::epsilon();
    const double qab = alpha + beta;
    const double qap = alpha + 1.0;
    const double qam = alpha - 1.0;
    double numerator = 1.0;
    double denominator = 1.0 - qab * value / qap;
    if (std::fabs(denominator) < fpmin) denominator = fpmin;
    denominator = 1.0 / denominator;
    double result = denominator;

    for (int iteration = 1; iteration <= maxit; iteration++) {
        const int m2 = 2 * iteration;
        double term = iteration * (beta - iteration) * value / ((qam + m2) * (alpha + m2));
        denominator = 1.0 + term * denominator;
        if (std::fabs(denominator) < fpmin) denominator = fpmin;
        numerator = 1.0 + term / numerator;
        if (std::fabs(numerator) < fpmin) numerator = fpmin;
        denominator = 1.0 / denominator;
        result *= denominator * numerator;
        term = -(alpha + iteration) * (qab + iteration) * value / ((alpha + m2) * (qap + m2));
        denominator = 1.0 + term * denominator;
        if (std::fabs(denominator) < fpmin) denominator = fpmin;
        numerator = 1.0 + term / numerator;
        if (std::fabs(numerator) < fpmin) numerator = fpmin;
        denominator = 1.0 / denominator;
        const double del = denominator * numerator;
        result *= del;
        if (std::fabs(del - 1.0) <= eps) break;
    }
    return result;
}

void gamma_series(double& gamser, const double shape, const double value, double& gln) {
    const int itmax = 500;
    const double eps = 1.0e-08;
    int iteration;
    double sum, del, shape_step;

    gln = log_gamma(shape);
    if (value <= 0.0) {
        if (value < 0.0) LOGGER.e(0, "x is less than 0 in routine gser");
        gamser = 0.0;
        return;
    }

    shape_step = shape;
    del = sum = 1.0 / shape;
    for (iteration = 0; iteration < itmax; iteration++) {
        ++shape_step;
        del *= value / shape_step;
        sum += del;
        if (std::fabs(del) < std::fabs(sum) * eps) {
            gamser = sum * std::exp(-value + shape * std::log(value) - gln);
            return;
        }
    }
    LOGGER.e(0, "a is too large, and ITMAX is too small in routine gser");
}

void gamma_continued_fraction(double& gammcf, const double shape, const double value, double& gln) {
    const int itmax = 100;
    const double eps = std::numeric_limits<double>::epsilon();
    const double fpmin = std::numeric_limits<double>::min() / eps;
    int i;
    double term, denominator_term, numerator, denominator, del, result;

    gln = log_gamma(shape);
    denominator_term = value + 1.0 - shape;
    numerator = 1.0 / fpmin;
    denominator = 1.0 / denominator_term;
    result = denominator;
    for (i = 1; i <= itmax; i++) {
        term = -i * (i - shape);
        denominator_term += 2.0;
        denominator = term * denominator + denominator_term;
        if (std::fabs(denominator) < fpmin) denominator = fpmin;
        numerator = denominator_term + term / numerator;
        if (std::fabs(numerator) < fpmin) numerator = fpmin;
        denominator = 1.0 / denominator;
        del = denominator * numerator;
        result *= del;
        if (std::fabs(del - 1.0) <= eps) break;
    }
    if (i > itmax) LOGGER.e(0, "a is too large, and ITMAX is too small in gcf");
    gammcf = std::exp(-value + shape * std::log(value) - gln) * result;
}

double gamma_p(const double shape, const double value) {
    double gamser, gammcf, gln;

    if (value < 0.0 || shape <= 0.0) LOGGER.e(0, "invalid arguments in routine gammp");

    if (value < shape + 1.0) {
        gamma_series(gamser, shape, value, gln);
        return gamser;
    }
    gamma_continued_fraction(gammcf, shape, value, gln);
    return 1.0 - gammcf;
}

double normal_upper(double value) {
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

double cumulant_first(double zeta, Eigen::VectorXd& lambda) {
    return (lambda.array() / (1.0 - 2.0 * zeta * lambda.array())).sum();
}

double cumulant_second(double zeta, Eigen::VectorXd& lambda) {
    return 2.0 * (lambda.array().square() /
                  (1.0 - 2.0 * zeta * lambda.array()).array().square())
                     .sum();
}

double cumulant_first_minus(double zeta, Eigen::VectorXd& lambda, double value) {
    return cumulant_first(zeta, lambda) - value;
}

double brent_cumulant_root(Eigen::VectorXd& lambda, double value, double lower_limit,
                           double upper_limit, double error_tol) {
    double lower = lower_limit;
    double upper = upper_limit;
    double previous = 0;
    double previous_previous = 1.7976931348623157E+308;

    double fa = cumulant_first_minus(lower, lambda, value);
    double fb = cumulant_first_minus(upper, lambda, value);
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

    while (!(fb == 0) && std::fabs(lower - upper) > error_tol) {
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
        } else if ((mflag && std::fabs(upper - previous) < error_tol) ||
                   (!mflag && std::fabs(previous - previous_previous) < error_tol)) {
            trial = (lower + upper) / 2;
            mflag = true;
        } else {
            mflag = false;
        }
        fs = cumulant_first_minus(trial, lambda, value);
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
        if (i > 1000) return upper_limit + 10;
    }
    return upper;
}

double saddlepoint_upper(double value, Eigen::VectorXd lambda) {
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

    const double hatzeta = brent_cumulant_root(lambda, value, lmin, lmax, 1e-08);
    if (hatzeta > lmax + 9) return 2.0;
    const double sign = hatzeta < 0.0 ? -1.0 : 1.0;
    const double root_term = sign * std::sqrt(2 * (hatzeta * value - cumulant(hatzeta, lambda)));
    const double second_term = hatzeta * std::sqrt(cumulant_second(hatzeta, lambda));

    if (std::fabs(hatzeta) < 1e-04) return 2.0;
    return normal_upper(root_term + std::log(second_term / root_term) / root_term);
}

double moment_upper(double value, const Eigen::VectorXd& lambda) {
    const double sum = lambda.sum();
    if (stat_lib::nearly_equal(sum, 0.0)) return 2.0;

    const double square_sum = lambda.dot(lambda);
    const double scale = square_sum / sum;
    const double degrees_of_freedom = sum * sum / square_sum;
    return distributions::chi_square_upper_sentinel(value / scale, degrees_of_freedom);
}

} // namespace

namespace distributions {

double incomplete_beta(double alpha, double beta, double value) {
    if (value < 0.0 || value > 1.0) LOGGER.e(0, "bad x in routine betai!");

    double bt = 0.0;
    if (value != 0.0 && value != 1.0) {
        bt = std::exp(log_gamma(alpha + beta) - log_gamma(alpha) - log_gamma(beta) +
                      alpha * std::log(value) + beta * std::log(1.0 - value));
    }
    if (value < (alpha + 1.0) / (alpha + beta + 2.0)) return bt * beta_continued_fraction(alpha, beta, value) / alpha;
    return 1.0 - bt * beta_continued_fraction(beta, alpha, 1.0 - value) / beta;
}

double student_t(double df, double t_value, bool two_tail) {
    const double p_value = incomplete_beta(df * 0.5, 0.5, df / (df + t_value * t_value));
    return two_tail ? p_value : p_value * 0.5;
}

double chi_square_upper(double df, double chi_square) {
    return 1 - gamma_p(df * 0.5, chi_square * 0.5);
}

double chi_square_upper_sentinel(double value, double df) {
    if (value < 0 || !std::isfinite(df) || df <= 0) return -9;
    if (std::isinf(value)) return 0.0;
    return stat_lib::pchisq(value, df);
}

double chi_square_quantile(double probability, double df) {
    if (std::isnan(probability) || probability <= 0) return -9;
    if (probability >= 1) return 0;
    if (df == 1) return stat_lib::qchisqd1(probability);

    double quantile;
    double upper_probability = 1 - probability;
    int st = 0;
    int which = 2;
    double bnd = 1;
    cdfchi(&which, &upper_probability, &probability, &quantile, &df, &st, &bnd);
    if (st != 0) return -9;
    return quantile;
}

std::vector<double> benjamini_hochberg(const std::vector<double>& p_values) {
    const int num_pvalues = p_values.size();
    double min_value = 1.0;
    std::vector<double> fdr(num_pvalues);
    std::vector<std::pair<double, int>> sorted(num_pvalues);

    for (int i = 0; i < num_pvalues; i++) sorted[i] = std::make_pair(p_values[i], i);
    std::stable_sort(sorted.begin(), sorted.end(), [](const auto& left, const auto& right) {
        return left.first > right.first;
    });

    for (int i = 0; i < num_pvalues; i++) {
        const double adjusted = static_cast<double>(num_pvalues) / (num_pvalues - i) * sorted[i].first;
        if (adjusted < min_value) min_value = adjusted;
        fdr[sorted[i].second] = std::min(1.0, min_value);
    }
    return fdr;
}

double weighted_chi_square_upper(double value, const Eigen::VectorXd& lambda) {
    double p_value = saddlepoint_upper(value, lambda);
    if (p_value > 1.0) p_value = moment_upper(value, lambda);
    return p_value;
}

} // namespace distributions
