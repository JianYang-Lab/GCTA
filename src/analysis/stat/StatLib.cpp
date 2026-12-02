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

#include "infra/cpu.h"

#include <Eigen/Dense>
#include <boost/math/distributions/beta.hpp>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/complement.hpp>
#include <boost/math/distributions/normal.hpp>

#include <cmath>
#include <limits>

namespace StatLib {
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

Eigen::VectorXd weightBetaMAF(const Eigen::VectorXd& MAF, double weight_alpha, double weight_beta) {
    boost::math::beta_distribution<> beta_weight(weight_alpha, weight_beta);
    int p_len = MAF.size();
    Eigen::VectorXd weights(p_len);
    for (int i = 0; i < p_len; i++) {
        double af = MAF[i];
        weights[i] = boost::math::pdf(beta_weight, af);
    }
    return weights;
}

double pnorm(double value, bool bLowerTail) {
    if (!std::isfinite(value)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (bLowerTail) {
        return boost::math::cdf(norm_dist, value);
    } else {
        return boost::math::cdf(boost::math::complement(norm_dist, value));
    }
}

// dimension rank size,  contrast_matrix shall be dimension * dimension double memory.
//  return true, success; false, unsuccess
bool rankContrast(int dimension, double* contrast_matrix) {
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

} // namespace StatLib
