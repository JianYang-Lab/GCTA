#include "analysis/he/HE.h"

#include "analysis/grm/SparseGRM.h"

#include <Eigen/Dense>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/complement.hpp>

#include <cmath>
#include <cstddef>
#include <iostream>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

namespace {

struct Expected {
    double slope_;
    double pvalue_;
    bool significant_;
};

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double first, double second, double tolerance = 1e-12) {
    return std::isfinite(first) && std::isfinite(second) && std::abs(first - second) <= tolerance;
}

Expected independent_regression(const std::vector<double>& phenotype, const std::vector<double>& relatedness) {
    const auto count = static_cast<double>(phenotype.size());
    const double z_mean = std::accumulate(phenotype.begin(), phenotype.end(), 0.0) / count;
    const double a_mean = std::accumulate(relatedness.begin(), relatedness.end(), 0.0) / count;
    double a_square_sum = 0.0;
    double az_sum = 0.0;
    for (size_t index = 0; index < phenotype.size(); index++) {
        const double centered_a = relatedness[index] - a_mean;
        a_square_sum += centered_a * centered_a;
        az_sum += centered_a * (phenotype[index] - z_mean);
    }

    const double slope = az_sum / a_square_sum;
    double residual_square_sum = 0.0;
    for (size_t index = 0; index < phenotype.size(); index++) {
        const double residual = (phenotype[index] - z_mean) - slope * (relatedness[index] - a_mean);
        residual_square_sum += residual * residual;
    }
    const double residual_variance = residual_square_sum / (phenotype.size() - 2);
    const double standard_error = std::sqrt(residual_variance / a_square_sum);
    const double z_score = slope / standard_error;
    const boost::math::chi_squared distribution(1.0);
    const double pvalue = boost::math::cdf(boost::math::complement(distribution, z_score * z_score));
    return {slope, pvalue, pvalue <= 0.05};
}

bool centered(const std::vector<double>& values) {
    return std::abs(std::accumulate(values.begin(), values.end(), 0.0)) < 1e-12;
}

bool run_case(const std::vector<double>& phenotype, const std::vector<double>& relatedness, double expected_slope) {
    const Expected expected = independent_regression(phenotype, relatedness);
    if (!check(close(expected.slope_, expected_slope), "test fixture slope differs")) return false;

    std::vector<double> z_with_p = phenotype;
    std::vector<double> a_with_p = relatedness;
    bool significant = !expected.significant_;
    double pvalue = -1.0;
    const double slope = he::regress(z_with_p, a_with_p, significant, pvalue);
    if (!check(close(slope, expected.slope_), "HE slope differs from independent least squares") ||
        !check(close(pvalue, expected.pvalue_), "HE p-value differs from independent chi-square calculation") ||
        !check(significant == expected.significant_, "HE significance threshold differs") ||
        !check(centered(z_with_p) && centered(a_with_p), "HE did not center its inputs in place")) return false;

    std::vector<double> z_without_p = phenotype;
    std::vector<double> a_without_p = relatedness;
    bool significant_without_p = !expected.significant_;
    const double slope_without_p = he::regress(z_without_p, a_without_p, significant_without_p);
    return check(close(slope_without_p, slope), "HE overloads return different slopes") &&
           check(significant_without_p == significant, "HE overloads return different significance");
}

using Relationships = std::map<std::pair<int, int>, double>;

Relationships relationships() {
    return {
        {{0, 1}, 0.5},
        {{0, 2}, 0.1},
        {{0, 3}, 0.2},
        {{1, 2}, 0.3},
        {{1, 3}, 0.4},
        {{2, 3}, 0.6},
    };
}

Expected independent_sparse_regression(const Eigen::VectorXd& pheno, const Relationships& relationships) {
    const auto num_indi = static_cast<int>(pheno.size());
    double ssy = 0.0;
    double xty0 = 0.0;
    double xty1 = 0.0;
    for (int row = 1; row < num_indi; row++) {
        for (int column = 0; column < row; column++) {
            const double product = pheno[row] * pheno[column];
            ssy += product * product;
            xty0 += product;
            xty1 += product * relationships.at({column, row});
        }
    }

    const auto xx00 = static_cast<double>(num_indi * num_indi);
    double xx01 = 0.0;
    double xx11 = 0.0;
    for (const auto& entry : relationships) {
        xx01 += entry.second;
        xx11 += entry.second * entry.second;
    }
    const double determinant = xx00 * xx11 - xx01 * xx01;
    const double inverse00 = xx11 / determinant;
    const double inverse01 = -xx01 / determinant;
    const double inverse11 = xx00 / determinant;
    const double beta0 = inverse00 * xty0 + inverse01 * xty1;
    const double slope = inverse01 * xty0 + inverse11 * xty1;
    const double sse = (ssy - beta0 * xty0 - slope * xty1) / (num_indi * num_indi - 2);
    const double variance = sse * inverse11;
    const double z_square = slope * slope / variance;
    const boost::math::chi_squared distribution(1.0);
    const double pvalue = boost::math::cdf(boost::math::complement(distribution, z_square));
    return {slope, pvalue, pvalue <= 0.05};
}

SpMat sparse_relationships(bool symmetric) {
    const Relationships entries = relationships();
    SpMat fam(4, 4);
    for (int index = 0; index < 4; index++) fam.insert(index, index) = 1.0;
    for (const auto& entry : entries) {
        const int row = entry.first.first;
        const int column = entry.first.second;
        fam.insert(row, column) = entry.second;
        if (symmetric) fam.insert(column, row) = entry.second;
    }
    fam.makeCompressed();
    return fam;
}

bool run_sparse_case(const Eigen::VectorXd& pheno, double expected_slope) {
    const Expected expected = independent_sparse_regression(pheno, relationships());
    if (!check(close(expected.slope_, expected_slope, 1e-10), "sparse test fixture slope differs")) return false;

    for (bool symmetric : {false, true}) {
        SpMat fam = sparse_relationships(symmetric);
        bool significant = !expected.significant_;
        double pvalue = -1.0;
        const double slope = he::regress(fam, pheno, significant, pvalue);
        if (!check(close(slope, expected.slope_, 1e-10), "sparse HE slope differs from independent normal equations") ||
            !check(close(pvalue, expected.pvalue_, 1e-10), "sparse HE p-value differs from independent chi-square calculation") ||
            !check(significant == expected.significant_, "sparse HE significance threshold differs")) return false;

        bool significant_without_p = !expected.significant_;
        const double slope_without_p = he::regress(fam, pheno, significant_without_p);
        if (!check(close(slope_without_p, slope, 1e-10), "sparse HE overloads return different slopes") ||
            !check(significant_without_p == significant, "sparse HE overloads return different significance")) return false;
    }
    return true;
}

bool check_invalid_sparse(const SpMat& fam) {
    const Eigen::VectorXd pheno = (Eigen::VectorXd(4) << 1.0, 2.0, 3.0, 4.0).finished();
    bool significant = true;
    double pvalue = 0.375;
    const double slope = he::regress(fam, pheno, significant, pvalue);
    return check(std::isnan(slope), "invalid sparse HE did not return NaN") &&
           check(!significant, "invalid sparse HE was marked significant") &&
           check(pvalue == 0.375, "invalid sparse HE modified the p-value");
}

} // namespace

int main() {
    if (!run_case({0.0, 1.0, 3.0}, {0.0, 1.0, 2.0}, 1.5)) {
        std::cerr << "significant HE regression failed" << std::endl;
        return 1;
    }
    if (!run_case({0.0, 0.0, 1.0}, {0.0, 1.0, 2.0}, 0.5)) {
        std::cerr << "nonsignificant HE regression failed" << std::endl;
        return 1;
    }

    const Eigen::VectorXd significant_pheno = (Eigen::VectorXd(4) << 1.0, 2.0, 3.0, 4.0).finished();
    if (!run_sparse_case(significant_pheno, 15.300492610837436)) {
        std::cerr << "significant sparse HE regression failed" << std::endl;
        return 1;
    }
    const Eigen::VectorXd nonsignificant_pheno = (Eigen::VectorXd(4) << 0.2, 1.0, -0.5, 1.5).finished();
    if (!run_sparse_case(nonsignificant_pheno, 0.10197044334975394)) {
        std::cerr << "nonsignificant sparse HE regression failed" << std::endl;
        return 1;
    }

    const SpMat empty(4, 4);
    if (!check_invalid_sparse(empty)) return 1;
    SpMat diagonal(4, 4);
    for (int index = 0; index < 4; index++) diagonal.insert(index, index) = 1.0;
    diagonal.makeCompressed();
    if (!check_invalid_sparse(diagonal)) return 1;
    return 0;
}
