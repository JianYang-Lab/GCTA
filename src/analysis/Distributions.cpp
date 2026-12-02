#include "analysis/Distributions.h"

#include "analysis/StatLib.h"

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
    double x, y, tmp, ser;
    static const double cof[6] = {76.18009172947146, -86.50532032941677,
                                  24.01409824083091, -1.231739572450155, 0.1208650973866179e-2,
                                  -0.5395239384953e-5};

    y = x = xx;
    tmp = x + 5.5;
    tmp -= (x + 0.5) * std::log(tmp);
    ser = 1.000000000190015;
    for (j = 0; j < 6; j++) ser += cof[j] / ++y;
    return -tmp + std::log(2.5066282746310005 * ser / x);
}

double betaContinuedFraction(double a, double b, double x) {
    const int MAXIT = 300;
    const double Eps = 1.0e-08;
    const double FPMIN = std::numeric_limits<double>::min() / std::numeric_limits<double>::epsilon();
    const double qab = a + b;
    const double qap = a + 1.0;
    const double qam = a - 1.0;
    double c = 1.0;
    double d = 1.0 - qab * x / qap;
    if (CommFunc::Abs(d) < FPMIN) d = FPMIN;
    d = 1.0 / d;
    double h = d;

    for (int m = 1; m <= MAXIT; m++) {
        const int m2 = 2 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if (CommFunc::Abs(d) < FPMIN) d = FPMIN;
        c = 1.0 + aa / c;
        if (CommFunc::Abs(c) < FPMIN) c = FPMIN;
        d = 1.0 / d;
        h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if (CommFunc::Abs(d) < FPMIN) d = FPMIN;
        c = 1.0 + aa / c;
        if (CommFunc::Abs(c) < FPMIN) c = FPMIN;
        d = 1.0 / d;
        const double del = d * c;
        h *= del;
        if (CommFunc::Abs(del - 1.0) <= Eps) break;
    }
    return h;
}

void gammaSeries(double& gamser, const double a, const double x, double& gln) {
    const int ITMAX = 500;
    const double Eps = 1.0e-08;
    int n;
    double sum, del, ap;

    gln = logGamma(a);
    if (x <= 0.0) {
        if (x < 0.0) LOGGER.e(0, "x is less than 0 in routine gser");
        gamser = 0.0;
        return;
    }

    ap = a;
    del = sum = 1.0 / a;
    for (n = 0; n < ITMAX; n++) {
        ++ap;
        del *= x / ap;
        sum += del;
        if (CommFunc::Abs(del) < CommFunc::Abs(sum) * Eps) {
            gamser = sum * std::exp(-x + a * std::log(x) - gln);
            return;
        }
    }
    LOGGER.e(0, "a is too large, and ITMAX is too small in routine gser");
}

void gammaContinuedFraction(double& gammcf, const double a, const double x, double& gln) {
    const int ITMAX = 100;
    const double EPS = std::numeric_limits<double>::epsilon();
    const double FPMIN = std::numeric_limits<double>::min() / EPS;
    int i;
    double an, b, c, d, del, h;

    gln = logGamma(a);
    b = x + 1.0 - a;
    c = 1.0 / FPMIN;
    d = 1.0 / b;
    h = d;
    for (i = 1; i <= ITMAX; i++) {
        an = -i * (i - a);
        b += 2.0;
        d = an * d + b;
        if (CommFunc::Abs(d) < FPMIN) d = FPMIN;
        c = b + an / c;
        if (CommFunc::Abs(c) < FPMIN) c = FPMIN;
        d = 1.0 / d;
        del = d * c;
        h *= del;
        if (CommFunc::Abs(del - 1.0) <= EPS) break;
    }
    if (i > ITMAX) LOGGER.e(0, "a is too large, and ITMAX is too small in gcf");
    gammcf = std::exp(-x + a * std::log(x) - gln) * h;
}

double gammaP(const double a, const double x) {
    double gamser, gammcf, gln;

    if (x < 0.0 || a <= 0.0) LOGGER.e(0, "invalid arguments in routine gammp");

    if (x < a + 1.0) {
        gammaSeries(gamser, a, x, gln);
        return gamser;
    }
    gammaContinuedFraction(gammcf, a, x, gln);
    return 1.0 - gammcf;
}

double normalUpper(double x) {
    double z = x > 0 ? -x : x;
    const double sqrt2pi = 2.50662827463;
    const double t0 = 1 / (1 + 0.2316419 * std::fabs(z));
    const double z1 = std::exp(-0.5 * z * z) / sqrt2pi;
    const double p0 = z1 * t0 * (0.31938153 + t0 * (-0.356563782 + t0 * (1.781477937 + t0 * (-1.821255978 + 1.330274429 * t0))));
    return x >= 0 ? p0 : 1.0 - p0;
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

double cumulantFirstMinus(double zeta, Eigen::VectorXd& lambda, double x) {
    return cumulantFirst(zeta, lambda) - x;
}

double brentCumulantRoot(Eigen::VectorXd& lambda, double x, double lowerLimit,
                         double upperLimit, double errorTol) {
    double a = lowerLimit;
    double b = upperLimit;
    double c = 0;
    double d = 1.7976931348623157E+308;

    double fa = cumulantFirstMinus(a, lambda, x);
    double fb = cumulantFirstMinus(b, lambda, x);
    double fc = 0;
    double s = 0;
    double fs = 0;

    if (fa * fb >= 0) return fa < fb ? a : b;

    if (std::fabs(fa) < std::fabs(fb)) {
        std::swap(a, b);
        std::swap(fa, fb);
    }

    c = a;
    fc = fa;
    bool mflag = true;
    int i = 0;

    while (!(fb == 0) && std::fabs(a - b) > errorTol) {
        if (fa != fc && fb != fc) {
            s = a * fb * fc / (fa - fb) / (fa - fc) +
                b * fa * fc / (fb - fa) / (fb - fc) +
                c * fa * fb / (fc - fa) / (fc - fb);
        } else {
            s = b - fb * (b - a) / (fb - fa);
        }

        const double tmp2 = (3 * a + b) / 4;
        if ((!(((s > tmp2) && (s < b)) || ((s < tmp2) && (s > b)))) ||
            (mflag && std::fabs(s - b) >= std::fabs(b - c) / 2) ||
            (!mflag && std::fabs(s - b) >= std::fabs(c - d) / 2)) {
            s = (a + b) / 2;
            mflag = true;
        } else if ((mflag && std::fabs(b - c) < errorTol) ||
                   (!mflag && std::fabs(c - d) < errorTol)) {
            s = (a + b) / 2;
            mflag = true;
        } else {
            mflag = false;
        }
        fs = cumulantFirstMinus(s, lambda, x);
        d = c;
        c = b;
        fc = fb;
        if (fa * fs < 0) {
            b = s;
            fb = fs;
        } else {
            a = s;
            fa = fs;
        }

        if (std::fabs(fa) < std::fabs(fb)) {
            std::swap(a, b);
            std::swap(fa, fb);
        }
        i++;
        if (i > 1000) return upperLimit + 10;
    }
    return b;
}

double saddlepointUpper(double x, Eigen::VectorXd lambda) {
    const double d = lambda.maxCoeff();
    if (d <= 0.0) return 2.0;
    lambda = lambda.array() / d;
    x = x / d;

    double lmin;
    const double m = lambda.minCoeff();
    if (m < 0.0) lmin = 0.499995 / m;
    else if (x > lambda.sum()) lmin = -0.01;
    else lmin = -0.5 * static_cast<double>(lambda.size()) / x;
    const double lmax = 0.499995 / lambda.maxCoeff();

    const double hatzeta = brentCumulantRoot(lambda, x, lmin, lmax, 1e-08);
    if (hatzeta > lmax + 9) return 2.0;
    const double sign = hatzeta < 0.0 ? -1.0 : 1.0;
    const double w = sign * std::sqrt(2 * (hatzeta * x - cumulant(hatzeta, lambda)));
    const double v = hatzeta * std::sqrt(cumulantSecond(hatzeta, lambda));

    if (std::fabs(hatzeta) < 1e-04) return 2.0;
    return normalUpper(w + std::log(v / w) / w);
}

double momentUpper(double x, const Eigen::VectorXd& lambda) {
    const double sum = lambda.sum();
    if (CommFunc::FloatEqual(sum, 0.0)) return 2.0;

    const double squareSum = lambda.dot(lambda);
    const double a = squareSum / sum;
    const double b = sum * sum / squareSum;
    return Distributions::chiSquareUpperSentinel(x / a, b);
}

} // namespace

namespace Distributions {

double incompleteBeta(double a, double b, double x) {
    if (x < 0.0 || x > 1.0) LOGGER.e(0, "bad x in routine betai!");

    double bt = 0.0;
    if (x != 0.0 && x != 1.0) {
        bt = std::exp(logGamma(a + b) - logGamma(a) - logGamma(b) +
                      a * std::log(x) + b * std::log(1.0 - x));
    }
    if (x < (a + 1.0) / (a + b + 2.0)) return bt * betaContinuedFraction(a, b, x) / a;
    return 1.0 - bt * betaContinuedFraction(b, a, 1.0 - x) / b;
}

double studentT(double df, double tValue, bool twoTail) {
    const double p = incompleteBeta(df * 0.5, 0.5, df / (df + tValue * tValue));
    return twoTail ? p : p * 0.5;
}

double chiSquareUpper(double df, double chiSquare) {
    return 1 - gammaP(df * 0.5, chiSquare * 0.5);
}

double chiSquareUpperSentinel(double x, double df) {
    if (x < 0 || !std::isfinite(df) || df <= 0) return -9;
    if (std::isinf(x)) return 0.0;
    return StatLib::pchisq(x, df);
}

double chiSquareQuantile(double q, double df) {
    if (std::isnan(q) || q <= 0) return -9;
    if (q >= 1) return 0;
    if (df == 1) return StatLib::qchisqd1(q);

    double x;
    double p = 1 - q;
    int st = 0;
    int w = 2;
    double bnd = 1;
    cdfchi(&w, &p, &q, &x, &df, &st, &bnd);
    if (st != 0) return -9;
    return x;
}

std::vector<double> benjaminiHochberg(const std::vector<double>& pValues) {
    const int n = pValues.size();
    double minValue = 1.0;
    std::vector<double> fdr(n);
    std::vector<std::pair<double, int>> sorted(n);

    for (int i = 0; i < n; i++) sorted[i] = std::make_pair(pValues[i], i);
    std::stable_sort(sorted.begin(), sorted.end(), [](const auto& a, const auto& b) {
        return a.first > b.first;
    });

    for (int i = 0; i < n; i++) {
        const double adjusted = static_cast<double>(n) / (n - i) * sorted[i].first;
        if (adjusted < minValue) minValue = adjusted;
        fdr[sorted[i].second] = CommFunc::Min(1.0, minValue);
    }
    return fdr;
}

double weightedChiSquareUpper(double x, const Eigen::VectorXd& lambda) {
    double pValue = saddlepointUpper(x, lambda);
    if (pValue > 1.0) pValue = momentUpper(x, lambda);
    return pValue;
}

} // namespace Distributions
