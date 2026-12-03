/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Some statistic functions

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once

#include <Eigen/Eigen>

#include <vector>

namespace StatLib {
double pchisqd1(double value);
double pchisqd2(double value);
double pchisq(double value, int df);
double pchisq(double value, double df);
double qchisqd1(double value);

double pnorm(double value, bool bLowerTail = false);

double mean(const std::vector<double>& values);
double median(const std::vector<double>& values);
double quantile(const Eigen::Ref<const Eigen::VectorXd>& vals, double prob);
double quantile(const std::vector<double>& vals, double prob);
double var(const std::vector<double>& values);
double cov(const std::vector<double>& values_x, const std::vector<double>& values_y);
bool nearlyEqual(double lhs, double rhs);
bool nearlyNotEqual(double lhs, double rhs);
double Sign(const double& value, const double& sign);

bool rankContrast(int dimension, double* contrast_matrix);

Eigen::VectorXd weightBetaMAF(const Eigen::VectorXd& MAF, double weight_alpha, double weight_beta);
} // namespace StatLib
