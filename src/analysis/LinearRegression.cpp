#include "analysis/LinearRegression.h"

#include "analysis/Distributions.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <vector>

Eigen::MatrixXd LinearRegression::fit(const std::vector<double>& y,
                                      const std::vector<double>& x,
                                      std::vector<double>& result, bool table) {
    const int n = x.size();
    if (n != static_cast<int>(y.size()) || n < 1) LOGGER.e(0, "The lengths of x and y do not match.");

    double xMean = 0.0;
    double yMean = 0.0;
    for (int i = 0; i < n; i++) {
        xMean += x[i];
        yMean += y[i];
    }
    xMean /= n;
    yMean /= n;

    double xVariance = 0.0;
    double yVariance = 0.0;
    double covariance = 0.0;
    for (int i = 0; i < n; i++) {
        double buffer = x[i] - xMean;
        xVariance += buffer * buffer;
        buffer = y[i] - yMean;
        yVariance += buffer * buffer;
    }
    xVariance /= n - 1.0;
    yVariance /= n - 1.0;
    for (int i = 0; i < n; i++) covariance += (x[i] - xMean) * (y[i] - yMean);
    covariance /= n - 1;

    double slope = 0.0;
    if (xVariance > 0.0) slope = covariance / xVariance;
    const double intercept = yMean - slope * xMean;
    double sse = 0.0;
    for (int i = 0; i < n; i++) {
        const double residual = y[i] - intercept - slope * x[i];
        sse += residual * residual;
    }

    double interceptSe = 0.0;
    double slopeSe = 0.0;
    if (xVariance > 0.0) {
        interceptSe = std::sqrt((sse / (n - 2.0)) *
                                (1.0 / n + xMean * xMean / (xVariance * (n - 1.0))));
        slopeSe = std::sqrt(sse / xVariance / (n - 1.0) / (n - 2.0));
    }

    double r = 0.0;
    double rSquared = 0.0;
    if (xVariance > 0.0 && yVariance > 0.0) {
        r = covariance / std::sqrt(yVariance * xVariance);
        rSquared = r * r;
    }
    double t = 0.0;
    if (slopeSe > 0.0) t = std::fabs(slope / slopeSe);
    double p = Distributions::studentT(n - 2.0, t, true);

    result.clear();
    result.push_back(slope);
    result.push_back(slopeSe);
    result.push_back(p);
    result.push_back(rSquared);
    result.push_back(r);

    Eigen::MatrixXd summary(3, 3);
    if (table) {
        summary(2, 0) = rSquared;
        summary(1, 0) = slope;
        summary(1, 1) = slopeSe;
        summary(1, 2) = p;
        if (interceptSe > 0.0) t = std::fabs(intercept / interceptSe);
        p = Distributions::studentT(n - 2.0, t, true);
        summary(0, 0) = intercept;
        summary(0, 1) = interceptSe;
        summary(0, 2) = p;
    }
    return summary;
}
