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
#include "analysis/stat/StatLib.h"

#include "infra/Logger.h"
#include "infra/numeric_backend.h"

#include <Eigen/Dense>
#include <boost/math/distributions/beta.hpp>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/complement.hpp>
#include <boost/math/distributions/normal.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace stat_lib {
boost::math::chi_squared dist1(1);
boost::math::chi_squared dist2(2);
boost::math::normal_distribution<> norm_dist(0.0, 1.0);

double pchisqd1(double value) {
    if (value > 0 && std::isfinite(value)) {
        return boost::math::cdf(boost::math::complement(dist1, value));
    } else {
        return std::numeric_limits<double>::quiet_NaN();
    }
}

double pchisqd2(double value) {
    if (value > 0 && std::isfinite(value)) {
        return boost::math::cdf(boost::math::complement(dist2, value));
    } else {
        return std::numeric_limits<double>::quiet_NaN();
    }
}

namespace {
double pchisq_upper(double value, double df) {
    if (value >= 0 && std::isfinite(value)) {
        boost::math::chi_squared distribution(df);
        return boost::math::cdf(boost::math::complement(distribution, value));
    }
    return std::numeric_limits<double>::quiet_NaN();
}
} // namespace

double pchisq(double value, int df) {
    return pchisq_upper(value, df);
}

double pchisq(double value, double df) {
    return pchisq_upper(value, df);
}

double qchisqd1(double value) {
    if (value > 0 && value <= 1) {
        return boost::math::quantile(boost::math::complement(dist1, value));
    } else if (value == 0) {
        return std::numeric_limits<double>::infinity();
    } else {
        return std::numeric_limits<double>::quiet_NaN();
    }
}

Eigen::VectorXd weight_beta_maf(const Eigen::VectorXd& maf, double weight_alpha, double weight_beta) {
    boost::math::beta_distribution<> beta_weight(weight_alpha, weight_beta);
    int p_len = maf.size();
    Eigen::VectorXd weights(p_len);
    for (int i = 0; i < p_len; i++) {
        double af = maf[i];
        weights[i] = boost::math::pdf(beta_weight, af);
    }
    return weights;
}

double pnorm(double value, bool b_lower_tail) {
    if (!std::isfinite(value)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (b_lower_tail) {
        return boost::math::cdf(norm_dist, value);
    } else {
        return boost::math::cdf(boost::math::complement(norm_dist, value));
    }
}

double mean(const std::vector<double>& values) {
    const int size = static_cast<int>(values.size());
    const double total = std::accumulate(values.begin(), values.end(), 0.0);
    return total / static_cast<double>(size);
}

double median(const std::vector<double>& values) {
    std::vector<double> sorted_values(values);
    const int size = static_cast<int>(sorted_values.size());
    if (size == 1) return sorted_values[0];
    std::stable_sort(sorted_values.begin(), sorted_values.end());
    if (size % 2 == 1) return sorted_values[(size - 1) / 2];
    else return (sorted_values[size / 2] + sorted_values[size / 2 - 1]) / 2;
}

double quantile(const Eigen::Ref<const Eigen::VectorXd>& vals, double prob) {
    if (prob < 0 || prob > 1) LOGGER.e(0, "requested quantile probability is invalid");
    if (vals.size() == 0) return std::numeric_limits<double>::quiet_NaN();
    double index = prob * (vals.size() - 1);
    unsigned below = std::floor(index), above = std::ceil(index);
    if (below == above) return vals[above];
    return (above - index) * vals[below] + (index - below) * vals[above];
}

double quantile(const std::vector<double>& vals, double prob) {
    return quantile(Eigen::Map<const Eigen::VectorXd>(vals.data(), vals.size()), prob);
}

double var(const std::vector<double>& values) {
    const int size = static_cast<int>(values.size());
    if (size <= 1) return (0.0);
    int i = 0;
    double mu = 0.0, s2 = 0.0;
    for (i = 0; i < size; i++) mu += values[i];
    mu /= static_cast<double>(size);
    for (i = 0; i < size; i++) s2 += (values[i] - mu) * (values[i] - mu);
    s2 /= static_cast<double>(size - 1);
    return (double)s2;
}

double cov(const std::vector<double>& values_x, const std::vector<double>& values_y) {
    const int size = static_cast<int>(values_x.size());
    int i = 0;
    double mu1 = 0.0, mu2 = 0.0, covariance = 0.0;
    for (i = 0; i < size; i++) {
        mu1 += values_x[i];
        mu2 += values_y[i];
    }
    mu1 /= static_cast<double>(size);
    mu2 /= static_cast<double>(size);

    for (i = 0; i < size; i++) covariance += (values_x[i] - mu1) * (values_y[i] - mu2);
    covariance /= static_cast<double>(size - 1);
    return covariance;
}

bool nearly_equal(double lhs, double rhs) {
    if (std::fabs(lhs - rhs) < std::numeric_limits<double>::epsilon()) return true;
    return false;
}

bool nearly_not_equal(double lhs, double rhs) {
    if (std::fabs(lhs - rhs) >= std::numeric_limits<double>::epsilon()) return true;
    return false;
}

// std::copysign is not equivalent: this legacy version compares against zero
// instead of reading sign bits, so it keeps -0.0 unchanged when both arguments
// are non-negative, treats -0.0 as a non-negative sign, and treats a NaN sign as
// negative, while copysign follows the sign bit of its second argument.
double sign(const double& value, const double& sign) {
    return sign >= 0 ? (value >= 0 ? value : -value) : (value >= 0 ? -value : value);
}

// dimension rank size,  contrast_matrix shall be dimension * dimension double memory.
//  return true, success; false, unsuccess
bool rank_contrast(int dimension, double* contrast_matrix) {
    double mean = 1.0 - (1.0 + dimension) / 2.0;

    // outer op
    auto* qr_matrix = new double[dimension * dimension];
    for (int i = 0; i < dimension; i++) {
        int base_index = i * dimension;
        for (int j = 0; j < dimension; j++) {
            qr_matrix[base_index + j] = pow(j + mean, i);
        }
    }

    auto* tau = new double[dimension];
    auto* work = new double[dimension];
    int info = 0;
    int lda = dimension;
    int lwork = dimension;
#if GCTA_CPU_x86
    dgeqrf(&dimension, &dimension, qr_matrix, &lda, tau, work, &lwork, &info);
#else
    dgeqrf_(&dimension, &dimension, qr_matrix, &lda, tau, work, &lwork, &info);
#endif
    if (info != 0) {
        return false;
    }

    double* contrast_out = contrast_matrix;
    for (int i = 0; i < dimension; i++) {
        int base_index = i * dimension;
        for (int j = 0; j < dimension; j++) {
            int index = base_index + j;
            if (i != j) {
                contrast_out[index] = 0.0;
            } else {
                contrast_out[index] = qr_matrix[index];
            }
        }
    }

    char side = 'L';
    char transpose_flag = 'N';
#if GCTA_CPU_x86
    dormqr(&side, &transpose_flag, &dimension, &dimension, &dimension, qr_matrix, &lda, tau, contrast_out,
           &lda, work, &lwork, &info);
#else
    dormqr_(&side, &transpose_flag, &dimension, &dimension, &dimension, qr_matrix, &lda, tau, contrast_out,
            &lda, work, &lwork, &info);
#endif
    if (info != 0) {
        return false;
    }

    for (int i = 0; i < dimension; i++) {
        double rdiv = 0;
        int base_index = i * dimension;
        for (int j = 0; j < dimension; j++) {
            rdiv += contrast_out[base_index + j] * contrast_out[base_index + j];
        }
        rdiv = 1.0 / sqrt(rdiv);
        for (int j = 0; j < dimension; j++) {
            contrast_out[base_index + j] = contrast_out[base_index + j] * rdiv;
        }
    }

    return true;
}

} // namespace stat_lib
