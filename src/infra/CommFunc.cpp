/*
 * Implementations of the commonly-used functions
 *
 * 2010 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */

#include "infra/CommFunc.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

double CommFunc::Abs(const double& value) {
    std::complex<double> cld(value);
    double ldAbs = std::abs(cld);
    return (ldAbs);
}

double CommFunc::sum(const std::vector<double>& values) {
    int size = values.size();
    int i = 0;
    double total = 0.0;
    for (i = 0; i < size; i++) total += values[i];
    return (double)total;
}

double CommFunc::mean(const std::vector<double>& values) {
    int size = values.size();
    int i = 0;
    double total = 0.0;
    for (i = 0; i < size; i++) total += values[i];
    total /= (double)size;
    return (double)total;
}

double CommFunc::median(const std::vector<double>& values) {
    std::vector<double> sorted_values(values);
    int size = sorted_values.size();
    if (size == 1) return sorted_values[0];
    std::stable_sort(sorted_values.begin(), sorted_values.end());
    if (size % 2 == 1) return sorted_values[(size - 1) / 2];
    else return (sorted_values[size / 2] + sorted_values[size / 2 - 1]) / 2;
}

double CommFunc::quantile(const Eigen::Ref<const Eigen::VectorXd>& vals, double prob) {
    if (prob < 0 || prob > 1) LOGGER.e(0, "requested quantile probability is invalid");
    if (vals.size() == 0) return std::numeric_limits<double>::quiet_NaN();
    double index = prob * (vals.size() - 1);
    unsigned below = std::floor(index), above = std::ceil(index);
    if (below == above) return vals[above];
    return (above - index) * vals[below] + (index - below) * vals[above];
}

double CommFunc::quantile(const std::vector<double>& vals, double prob) {
    return quantile(Eigen::Map<const Eigen::VectorXd>(vals.data(), vals.size()), prob);
}

double CommFunc::var(const std::vector<double>& values) {
    int size = values.size();
    if (size <= 1) return (0.0);
    int i = 0;
    double mu = 0.0, s2 = 0.0;
    for (i = 0; i < size; i++) mu += values[i];
    mu /= (double)size;
    for (i = 0; i < size; i++) s2 += (values[i] - mu) * (values[i] - mu);
    s2 /= (double)(size - 1);
    return (double)s2;
}

double CommFunc::cov(const std::vector<double>& values_x, const std::vector<double>& values_y) {
    int size = values_x.size();
    int i = 0;
    double mu1 = 0.0, mu2 = 0.0, covariance = 0.0;
    for (i = 0; i < size; i++) {
        mu1 += values_x[i];
        mu2 += values_y[i];
    }
    mu1 /= (double)size;
    mu2 /= (double)size;

    for (i = 0; i < size; i++) covariance += (values_x[i] - mu1) * (values_y[i] - mu2);
    covariance /= (double)(size - 1);
    return covariance;
}

bool CommFunc::FloatEqual(double lhs, double rhs) {
    if (Abs(lhs - rhs) < FloatErr) return true;
    return false;
}

bool CommFunc::FloatNotEqual(double lhs, double rhs) {
    if (Abs(lhs - rhs) >= FloatErr) return true;
    return false;
}

const double CommFunc::Sqr(const double& value) {
    return value * value;
}

const double CommFunc::Max(const double& lhs, const double& rhs) {
    return rhs > lhs ? (rhs) : (lhs);
}

const double CommFunc::Min(const double& lhs, const double& rhs) {
    return rhs < lhs ? (rhs) : (lhs);
}

const double CommFunc::Sign(const double& value, const double& sign) {
    return sign >= 0 ? (value >= 0 ? value : -value) : (value >= 0 ? -value : value);
}

int CommFunc::rand_seed() {
    std::stringstream str_strm;
    str_strm << time(nullptr);
    std::string seed_str = str_strm.str();
    std::reverse(seed_str.begin(), seed_str.end());
    seed_str.erase(seed_str.begin() + 7, seed_str.end());
    return (abs(atoi(seed_str.c_str())));
}

void CommFunc::FileExist(std::string filename) {
    std::ifstream ifile(filename.c_str());
    if (!ifile) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
}
