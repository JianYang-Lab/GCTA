#include "analysis/fastgwa/LinearRegression.h"

#include "analysis/stat/Distributions.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <vector>

Eigen::MatrixXd LinearRegression::fit(const std::vector<double>& phenotypes,
                                      const std::vector<double>& predictor,
                                      std::vector<double>& result, bool table) {
    const int num_samples = predictor.size();
    if (num_samples != static_cast<int>(phenotypes.size()) || num_samples < 1) LOGGER.e(0, "The lengths of x and y do not match.");

    double xMean = 0.0;
    double yMean = 0.0;
    for (int i = 0; i < num_samples; i++) {
        xMean += predictor[i];
        yMean += phenotypes[i];
    }
    xMean /= num_samples;
    yMean /= num_samples;

    double xVariance = 0.0;
    double yVariance = 0.0;
    double covariance = 0.0;
    for (int i = 0; i < num_samples; i++) {
        double deviation = predictor[i] - xMean;
        xVariance += deviation * deviation;
        deviation = phenotypes[i] - yMean;
        yVariance += deviation * deviation;
    }
    xVariance /= num_samples - 1.0;
    yVariance /= num_samples - 1.0;
    for (int i = 0; i < num_samples; i++) covariance += (predictor[i] - xMean) * (phenotypes[i] - yMean);
    covariance /= num_samples - 1;

    double slope = 0.0;
    if (xVariance > 0.0) slope = covariance / xVariance;
    const double intercept = yMean - slope * xMean;
    double sse = 0.0;
    for (int i = 0; i < num_samples; i++) {
        const double residual = phenotypes[i] - intercept - slope * predictor[i];
        sse += residual * residual;
    }

    double interceptSe = 0.0;
    double slopeSe = 0.0;
    if (xVariance > 0.0) {
        interceptSe = std::sqrt((sse / (num_samples - 2.0)) *
                                (1.0 / num_samples + xMean * xMean / (xVariance * (num_samples - 1.0))));
        slopeSe = std::sqrt(sse / xVariance / (num_samples - 1.0) / (num_samples - 2.0));
    }

    double correlation = 0.0;
    double rSquared = 0.0;
    if (xVariance > 0.0 && yVariance > 0.0) {
        correlation = covariance / std::sqrt(yVariance * xVariance);
        rSquared = correlation * correlation;
    }
    double t_statistic = 0.0;
    if (slopeSe > 0.0) t_statistic = std::fabs(slope / slopeSe);
    double p_value = Distributions::studentT(num_samples - 2.0, t_statistic, true);

    result.clear();
    result.push_back(slope);
    result.push_back(slopeSe);
    result.push_back(p_value);
    result.push_back(rSquared);
    result.push_back(correlation);

    Eigen::MatrixXd summary(3, 3);
    if (table) {
        summary(2, 0) = rSquared;
        summary(1, 0) = slope;
        summary(1, 1) = slopeSe;
        summary(1, 2) = p_value;
        if (interceptSe > 0.0) t_statistic = std::fabs(intercept / interceptSe);
        p_value = Distributions::studentT(num_samples - 2.0, t_statistic, true);
        summary(0, 0) = intercept;
        summary(0, 1) = interceptSe;
        summary(0, 2) = p_value;
    }
    return summary;
}
