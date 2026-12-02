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

#include <cstdio>

#include <Eigen/StdVector>

#include <algorithm>
#include <complex>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <limits>
#include <vector>

namespace CommFunc {
const double FloatErr = std::numeric_limits<double>::epsilon();
double Abs(const double& x);
double sum(const std::vector<double>& x);
double mean(const std::vector<double>& x);
double median(const std::vector<double>& x);
double quantile(const Eigen::Ref<const Eigen::VectorXd>& vals, double prob);
double quantile(const std::vector<double>& vals, double prob);
double var(const std::vector<double>& x);
double cov(const std::vector<double>& x, const std::vector<double>& y);
bool FloatEqual(double lhs, double rhs);
bool FloatNotEqual(double lhs, double rhs);
const double Sqr(const double& a);
const double Max(const double& a, const double& b);
const double Min(const double& a, const double& b);
const double Sign(const double& a, const double& b);
int rand_seed(); // positive value, return random seed using the system time
void FileExist(std::string filename);
} // namespace CommFunc
