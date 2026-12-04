#include "analysis/fastgwa/LinearRegression.h"

#include "analysis/stat/Distributions.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <vector>

Eigen::MatrixXd linear_regression::fit(const std::vector<double>& phenotypes,
                                       const std::vector<double>& predictor,
                                       std::vector<double>& result, bool table) {
    const int num_samples = predictor.size();
    if (num_samples != static_cast<int>(phenotypes.size()) || num_samples < 1) LOGGER.e(0, "The lengths of x and y do not match.");

    double x_mean = 0.0;
    double y_mean = 0.0;
    for (int i = 0; i < num_samples; i++) {
        x_mean += predictor[i];
        y_mean += phenotypes[i];
    }
    x_mean /= num_samples;
    y_mean /= num_samples;

    double x_variance = 0.0;
    double y_variance = 0.0;
    double covariance = 0.0;
    for (int i = 0; i < num_samples; i++) {
        double deviation = predictor[i] - x_mean;
        x_variance += deviation * deviation;
        deviation = phenotypes[i] - y_mean;
        y_variance += deviation * deviation;
    }
    x_variance /= num_samples - 1.0;
    y_variance /= num_samples - 1.0;
    for (int i = 0; i < num_samples; i++) covariance += (predictor[i] - x_mean) * (phenotypes[i] - y_mean);
    covariance /= num_samples - 1;

    double slope = 0.0;
    if (x_variance > 0.0) slope = covariance / x_variance;
    const double intercept = y_mean - slope * x_mean;
    double sse = 0.0;
    for (int i = 0; i < num_samples; i++) {
        const double residual = phenotypes[i] - intercept - slope * predictor[i];
        sse += residual * residual;
    }

    double intercept_se = 0.0;
    double slope_se = 0.0;
    if (x_variance > 0.0) {
        intercept_se = std::sqrt((sse / (num_samples - 2.0)) *
                                 (1.0 / num_samples + x_mean * x_mean / (x_variance * (num_samples - 1.0))));
        slope_se = std::sqrt(sse / x_variance / (num_samples - 1.0) / (num_samples - 2.0));
    }

    double correlation = 0.0;
    double r_squared = 0.0;
    if (x_variance > 0.0 && y_variance > 0.0) {
        correlation = covariance / std::sqrt(y_variance * x_variance);
        r_squared = correlation * correlation;
    }
    double t_statistic = 0.0;
    if (slope_se > 0.0) t_statistic = std::fabs(slope / slope_se);
    double p_value = distributions::student_t(num_samples - 2.0, t_statistic, true);

    result.clear();
    result.push_back(slope);
    result.push_back(slope_se);
    result.push_back(p_value);
    result.push_back(r_squared);
    result.push_back(correlation);

    Eigen::MatrixXd summary(3, 3);
    if (table) {
        summary(2, 0) = r_squared;
        summary(1, 0) = slope;
        summary(1, 1) = slope_se;
        summary(1, 2) = p_value;
        if (intercept_se > 0.0) t_statistic = std::fabs(intercept / intercept_se);
        p_value = distributions::student_t(num_samples - 2.0, t_statistic, true);
        summary(0, 0) = intercept;
        summary(0, 1) = intercept_se;
        summary(0, 2) = p_value;
    }
    return summary;
}
