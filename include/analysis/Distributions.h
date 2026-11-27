#ifndef DISTRIBUTIONS_H
#define DISTRIBUTIONS_H

#include <Eigen/Dense>

#include <vector>

namespace Distributions {
    double chiSquareUpper(double df, double chiSquare);
    double chiSquareUpperSentinel(double x, double df);
    double chiSquareQuantile(double q, double df);
    std::vector<double> benjaminiHochberg(const std::vector<double> &pValues);
    double weightedChiSquareUpper(double x, const Eigen::VectorXd &lambda);
    double incompleteBeta(double a, double b, double x);
    double studentT(double df, double tValue, bool twoTail = true);
}

#endif
