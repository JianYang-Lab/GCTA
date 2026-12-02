/*
 * Interface to the commonly-used functions
 *
 * 2010 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */

#pragma once

#include <Eigen/StdVector>

#include <limits>
#include <string>
#include <vector>

namespace CommFunc {
constexpr double FloatErr = std::numeric_limits<double>::epsilon();
double Abs(const double& value);
double sum(const std::vector<double>& values);
double mean(const std::vector<double>& values);
double median(const std::vector<double>& values);
double quantile(const Eigen::Ref<const Eigen::VectorXd>& vals, double prob);
double quantile(const std::vector<double>& vals, double prob);
double var(const std::vector<double>& values);
double cov(const std::vector<double>& values_x, const std::vector<double>& values_y);
bool FloatEqual(double lhs, double rhs);
bool FloatNotEqual(double lhs, double rhs);
const double Sqr(const double& value);
const double Max(const double& lhs, const double& rhs);
const double Min(const double& lhs, const double& rhs);
const double Sign(const double& value, const double& sign);
int rand_seed(); // positive value, return random seed using the system time
void FileExist(std::string filename);
} // namespace CommFunc
