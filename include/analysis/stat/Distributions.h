#pragma once

#include <Eigen/Dense>

#include <vector>

namespace distributions {
double chi_square_upper(double df, double chi_square);
double chi_square_upper_sentinel(double value, double df);
double chi_square_quantile(double probability, double df);
std::vector<double> benjamini_hochberg(const std::vector<double>& p_values);
double weighted_chi_square_upper(double value, const Eigen::VectorXd& lambda);
double incomplete_beta(double alpha, double beta, double value);
double student_t(double df, double t_value, bool two_tail = true);
} // namespace distributions
