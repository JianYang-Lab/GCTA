#pragma once

#include <Eigen/Dense>

#include <vector>

namespace Distributions {
double chiSquareUpper(double df, double chiSquare);
double chiSquareUpperSentinel(double value, double df);
double chiSquareQuantile(double probability, double df);
std::vector<double> benjaminiHochberg(const std::vector<double>& pValues);
double weightedChiSquareUpper(double value, const Eigen::VectorXd& lambda);
double incompleteBeta(double alpha, double beta, double value);
double studentT(double df, double tValue, bool twoTail = true);
} // namespace Distributions
