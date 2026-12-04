#include "infra/numeric_backend.h"

#include "analysis/he/HEBivariate.h"

#include "analysis/stat/Distributions.h"
#include "analysis/he/HERegression.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <ios>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

template <typename Scalar>
he_bivariate::Layout<Scalar> he_bivariate::align_phenotypes(
    const std::vector<std::string>& common_ids,
    const std::vector<std::string>& phenotype_ids,
    const std::vector<std::vector<std::string>>& phenotype_values,
    int selected_trait, int second_trait,
    const std::vector<std::string>& grm_ids) {
    Layout<Scalar> layout;
    layout.first_phenotype_ = he_regression::Vector<Scalar>::Zero(common_ids.size());
    layout.second_phenotype_ = he_regression::Vector<Scalar>::Zero(common_ids.size());

    std::vector<int> phenotype_keep;
    lookup_indices(common_ids, phenotype_ids, phenotype_keep);

    std::vector<std::string> first_ids;
    std::vector<std::string> second_ids;
    unsigned long n1 = 0, n2 = 0;
    for (std::size_t i = 0; i < phenotype_keep.size(); i++) {
        const int index = phenotype_keep[i];
        const std::string& first = phenotype_values[index][selected_trait - 1];
        if (first != "NA" && first != "-9") {
            first_ids.push_back(common_ids[i]);
            layout.first_phenotype_[n1++] = atof(first.c_str());
        }
        const std::string& second = phenotype_values[index][second_trait - 1];
        if (second != "NA" && second != "-9") {
            second_ids.push_back(common_ids[i]);
            layout.second_phenotype_[n2++] = atof(second.c_str());
        }
    }
    layout.first_phenotype_.conservativeResize(n1);
    layout.second_phenotype_.conservativeResize(n2);

    LOGGER << layout.first_phenotype_.size() << " non-missing phenotypes for trait #1 and "
           << layout.second_phenotype_.size() << " for trait #2" << std::endl;
    if (layout.first_phenotype_.size() == 0) LOGGER.e(0, "no non-missing phenotypes for trait 1.");
    if (layout.second_phenotype_.size() == 0) LOGGER.e(0, "no non-missing phenotypes for trait 2.");

    lookup_indices(first_ids, grm_ids, layout.first_grm_keep_);
    lookup_indices(second_ids, grm_ids, layout.second_grm_keep_);
    return layout;
}

template <typename Scalar>
void he_bivariate::run(const Input<Scalar>& input) {
    using he_regression::Matrix;
    using he_regression::Vector;

    const unsigned long n1 = input.first_phenotype_.size();
    const unsigned long n2 = input.second_phenotype_.size();
    const int component_count = input.readers_.size();
    const int term_count = component_count + 1;
    Vector<Scalar> y1 = input.first_phenotype_;
    Vector<Scalar> y2 = input.second_phenotype_;

    LOGGER << "\nPerforming Haseman-Elston regression ...\n"
           << std::endl;
    LOGGER << "Standardising the phenotype ..." << std::endl;
    y1.array() -= y1.mean();
    y2.array() -= y2.mean();
    y1.array() /= std::sqrt(y1.squaredNorm() / (n1 - 1.0));
    y2.array() /= std::sqrt(y2.squaredNorm() / (n2 - 1.0));

    std::vector<Matrix<Scalar>> lhs(3);
    std::vector<Vector<Scalar>> rhs(3);
    std::vector<std::vector<Matrix<Scalar>>> lhs_jk(3);
    std::vector<std::vector<Vector<Scalar>>> rhs_jk(3);
    const unsigned long minn = std::min(n1, n2);
    const unsigned long maxn = std::max(n1, n2);
    const std::vector<unsigned long> n_obs = {n1 * (n1 - 1) / 2, n2 * (n2 - 1) / 2, n1 * n2};
    const std::vector<unsigned long> n_jk = {n1, n2, minn};
    double z_score = 0.0;
    std::vector<double> total_ss = {0.0, 0.0, 0.0};
    for (int trait_index = 0; trait_index < 3; trait_index++) {
        lhs[trait_index].setZero(term_count, term_count);
        lhs[trait_index](0, 0) = n_obs[trait_index];
        rhs[trait_index].setZero(term_count);
        lhs_jk[trait_index].resize(n_jk[trait_index]);
        rhs_jk[trait_index].resize(n_jk[trait_index]);
    }

    for (unsigned long i = 0; i < n1; i++) {
        lhs_jk[0][i].setZero(term_count, term_count);
        lhs_jk[0][i](0, 0) = n1 - 1;
        rhs_jk[0][i].setZero(term_count);
        for (unsigned long j = 0; j < i; j++) {
            z_score = y1[i] * y1[j];
            rhs[0][0] += z_score;
            rhs_jk[0][i][0] += z_score;
            rhs_jk[0][j][0] += z_score;
            total_ss[0] += z_score * z_score;
        }
    }
    for (unsigned long i = 0; i < n2; i++) {
        lhs_jk[1][i].setZero(term_count, term_count);
        lhs_jk[1][i](0, 0) = n2 - 1;
        rhs_jk[1][i].setZero(term_count);
        for (unsigned long j = 0; j < i; j++) {
            z_score = y2[i] * y2[j];
            rhs[1][0] += z_score;
            rhs_jk[1][i][0] += z_score;
            rhs_jk[1][j][0] += z_score;
            total_ss[1] += z_score * z_score;
        }
    }

    Vector<Scalar>* ymin = minn == n1 ? &y1 : &y2;
    Vector<Scalar>* ymax = maxn == n1 ? &y1 : &y2;
    for (unsigned long i = 0; i < minn; i++) {
        lhs_jk[2][i].setZero(term_count, term_count);
        lhs_jk[2][i](0, 0) = n1 + n2 - 1;
        rhs_jk[2][i].setZero(term_count);
    }
    for (unsigned long i = 0; i < minn; i++) {
        for (unsigned long j = 0; j < maxn; j++) {
            z_score = (*ymin)[i] * (*ymax)[j];
            rhs[2][0] += z_score;
            if (j < minn) {
                rhs_jk[2][i][0] += z_score;
                rhs_jk[2][j][0] += z_score;
            }
            if (i == j) rhs_jk[2][i][0] -= z_score;
            total_ss[2] += z_score * z_score;
        }
    }

    LOGGER << "Constructing ordinary least squares equations ..." << std::endl;
    Vector<Scalar> aij(component_count);
    float genotype_value = 0.0;
    float lhs_value = 0.0f;
    float rhs_value = 0.0f;
    long t1i = 0, t2i = 0, t12i = 0, t21i = 0;
    long t1j = 0, t2j = 0, t12j = 0, t21j = 0;
    // A cursor equal to the list length means the individual has no counterpart
    // in that trait, which must never be looked up.
    const auto keep_matches = [](const std::vector<int>& keep, long cursor, int individual) {
        return cursor >= 0 && cursor < static_cast<long>(keep.size()) &&
               individual == keep[cursor];
    };
    unsigned long count[] = {0, 0, 0};
    for (int i = 0; i < input.grm_individuals_; i++) {
        t1j = t2j = t12j = t21j = 0;
        for (int j = 0; j <= i; j++) {
            for (int k = 0; k < component_count; k++) {
                genotype_value = input.readers_[k]();
                if (i == j) continue;

                if (keep_matches(input.first_grm_keep_, t1i, i) &&
                    keep_matches(input.first_grm_keep_, t1j, j)) {
                    aij[k] = genotype_value;
                    const int row_index = k + 1;
                    lhs[0](0, row_index) = lhs[0](row_index, 0) += aij[k];
                    lhs_jk[0][t1i](0, row_index) = lhs_jk[0][t1i](row_index, 0) += aij[k];
                    lhs_jk[0][t1j](0, row_index) = lhs_jk[0][t1j](row_index, 0) += aij[k];
                    for (int component_index = 0; component_index <= k; component_index++) {
                        const int col_index = component_index + 1;
                        lhs_value = aij[k] * aij[component_index];
                        lhs[0](col_index, row_index) = lhs[0](row_index, col_index) += lhs_value;
                        lhs_jk[0][t1i](col_index, row_index) = lhs_jk[0][t1i](row_index, col_index) += lhs_value;
                        lhs_jk[0][t1j](col_index, row_index) = lhs_jk[0][t1j](row_index, col_index) += lhs_value;
                    }
                    rhs_value = aij[k] * y1[t1i] * y1[t1j];
                    rhs[0][row_index] += rhs_value;
                    rhs_jk[0][t1i][row_index] += rhs_value;
                    rhs_jk[0][t1j][row_index] += rhs_value;
                    if (k == component_count - 1) {
                        ++t1j;
                        ++count[0];
                    }
                }

                if (keep_matches(input.second_grm_keep_, t2i, i) &&
                    keep_matches(input.second_grm_keep_, t2j, j)) {
                    aij[k] = genotype_value;
                    const int row_index = k + 1;
                    lhs[1](0, row_index) = lhs[1](row_index, 0) += aij[k];
                    lhs_jk[1][t2i](0, row_index) = lhs_jk[1][t2i](row_index, 0) += aij[k];
                    lhs_jk[1][t2j](0, row_index) = lhs_jk[1][t2j](row_index, 0) += aij[k];
                    for (int component_index = 0; component_index <= k; component_index++) {
                        const int col_index = component_index + 1;
                        lhs_value = aij[k] * aij[component_index];
                        lhs[1](col_index, row_index) = lhs[1](row_index, col_index) += lhs_value;
                        lhs_jk[1][t2i](col_index, row_index) = lhs_jk[1][t2i](row_index, col_index) += lhs_value;
                        lhs_jk[1][t2j](col_index, row_index) = lhs_jk[1][t2j](row_index, col_index) += lhs_value;
                    }
                    rhs_value = aij[k] * y2[t2i] * y2[t2j];
                    rhs[1][row_index] += rhs_value;
                    rhs_jk[1][t2i][row_index] += rhs_value;
                    rhs_jk[1][t2j][row_index] += rhs_value;
                    if (k == component_count - 1) {
                        ++t2j;
                        ++count[1];
                    }
                }

                if (keep_matches(input.first_grm_keep_, t12i, i) &&
                    keep_matches(input.second_grm_keep_, t21j, j)) {
                    aij[k] = genotype_value;
                    const int row_index = k + 1;
                    lhs[2](0, row_index) = lhs[2](row_index, 0) += aij[k];
                    if (t12i < static_cast<long>(minn) && t21j < static_cast<long>(minn)) {
                        lhs_jk[2][t12i](0, row_index) = lhs_jk[2][t12i](row_index, 0) += aij[k];
                        lhs_jk[2][t21j](0, row_index) = lhs_jk[2][t21j](row_index, 0) += aij[k];
                    }
                    if (t12i == t21j) {
                        lhs_jk[2][t12i](0, row_index) = lhs_jk[2][t12i](row_index, 0) -= aij[k];
                    }
                    for (int component_index = 0; component_index <= k; component_index++) {
                        const int col_index = component_index + 1;
                        lhs_value = aij[k] * aij[component_index];
                        lhs[2](col_index, row_index) = lhs[2](row_index, col_index) += lhs_value;
                        if (t12i < static_cast<long>(minn) && t21j < static_cast<long>(minn)) {
                            lhs_jk[2][t12i](col_index, row_index) = lhs_jk[2][t12i](row_index, col_index) += lhs_value;
                            lhs_jk[2][t21j](col_index, row_index) = lhs_jk[2][t21j](row_index, col_index) += lhs_value;
                        }
                        if (t12i == t21j) {
                            lhs_jk[2][t12i](col_index, row_index) = lhs_jk[2][t12i](row_index, col_index) -= lhs_value;
                        }
                    }
                    rhs_value = aij[k] * y1[t12i] * y2[t21j];
                    rhs[2][row_index] += rhs_value;
                    if (t12i < static_cast<long>(minn) && t21j < static_cast<long>(minn)) {
                        rhs_jk[2][t12i][row_index] += rhs_value;
                        rhs_jk[2][t21j][row_index] += rhs_value;
                    }
                    if (t12i == t21j) {
                        rhs_jk[2][t12i][row_index] -= rhs_value;
                    }
                    if (k == component_count - 1) {
                        ++t21j;
                        ++count[2];
                    }
                } else if (keep_matches(input.second_grm_keep_, t21i, i) &&
                           keep_matches(input.first_grm_keep_, t12j, j)) {
                    aij[k] = genotype_value;
                    const int row_index = k + 1;
                    lhs[2](0, row_index) = lhs[2](row_index, 0) += aij[k];
                    if (t21i < static_cast<long>(minn) && t12j < static_cast<long>(minn)) {
                        lhs_jk[2][t12j](0, row_index) = lhs_jk[2][t12j](row_index, 0) += aij[k];
                        lhs_jk[2][t21i](0, row_index) = lhs_jk[2][t21i](row_index, 0) += aij[k];
                    }
                    if (t21i == t12j) {
                        lhs_jk[2][t12j](0, row_index) = lhs_jk[2][t12j](row_index, 0) -= aij[k];
                    }
                    for (int component_index = 0; component_index <= k; component_index++) {
                        const int col_index = component_index + 1;
                        lhs_value = aij[k] * aij[component_index];
                        lhs[2](col_index, row_index) = lhs[2](row_index, col_index) += lhs_value;
                        if (t21i < static_cast<long>(minn) && t12j < static_cast<long>(minn)) {
                            lhs_jk[2][t12j](col_index, row_index) = lhs_jk[2][t12j](row_index, col_index) += lhs_value;
                            lhs_jk[2][t21i](col_index, row_index) = lhs_jk[2][t21i](row_index, col_index) += lhs_value;
                        }
                        if (t21i == t12j) {
                            lhs_jk[2][t12j](col_index, row_index) = lhs_jk[2][t12j](row_index, col_index) -= lhs_value;
                        }
                    }
                    rhs_value = aij[k] * y1[t12j] * y2[t21i];
                    rhs[2][row_index] += rhs_value;
                    if (t21i < static_cast<long>(minn) && t12j < static_cast<long>(minn)) {
                        rhs_jk[2][t12j][row_index] += rhs_value;
                        rhs_jk[2][t21i][row_index] += rhs_value;
                    }
                    if (t21i == t12j) {
                        rhs_jk[2][t12j][row_index] -= rhs_value;
                    }
                    if (k == component_count - 1) {
                        ++t12j;
                        ++count[2];
                    }
                }
            }
        }

        if (keep_matches(input.first_grm_keep_, t1i, i) && t1i < static_cast<long>(n1) - 1) ++t1i;
        if (keep_matches(input.second_grm_keep_, t2i, i) && t2i < static_cast<long>(n2) - 1) ++t2i;
        if (keep_matches(input.first_grm_keep_, t12i, i)) ++t12i;
        if (keep_matches(input.second_grm_keep_, t21i, i)) ++t21i;
    }

    LOGGER << "\n length of covariates:" << std::endl;
    LOGGER << "\t trait1:  " << count[0] << std::endl;
    LOGGER << "\t trait2:  " << count[1] << std::endl;
    LOGGER << "\t trait12: " << count[2] << std::endl;
    input.close_inputs_();

    Matrix<Scalar> lhs_all;
    lhs_all.setZero(3 * term_count, 3 * term_count);
    lhs_all.topLeftCorner(term_count, term_count) = lhs[0];
    lhs_all.block(term_count, term_count, term_count, term_count) = lhs[1];
    lhs_all.bottomRightCorner(term_count, term_count) = lhs[2];
    LOGGER << "\nLeft-hand side of OLS equations (X'X)\n"
           << lhs_all << std::endl
           << std::endl;

    std::vector<Matrix<Scalar>> inv_lhs(3);
    std::vector<Vector<Scalar>> beta(3);
    std::vector<Vector<Scalar>> se(3);
    std::vector<Vector<Scalar>> pval(3);
    std::vector<double> vare(3);
    std::vector<unsigned long> df(3);
    Vector<Scalar> kvec;
    kvec.setOnes(term_count);
    kvec[0] = 0.0;
    std::vector<double> beta_sum(3);
    std::vector<double> se_sum(3);
    std::vector<double> pval_sum(3);
    for (int trait_index = 0; trait_index < 3; trait_index++) {
        inv_lhs[trait_index] = lhs[trait_index].inverse();
        beta[trait_index] = inv_lhs[trait_index] * rhs[trait_index];
        const double sse = total_ss[trait_index] - beta[trait_index].dot(rhs[trait_index]);
        df[trait_index] = n_obs[trait_index] - term_count;
        vare[trait_index] = sse / df[trait_index];
        se[trait_index] = (inv_lhs[trait_index].diagonal() * vare[trait_index]).array().sqrt();
        const Vector<Scalar> tstat = (beta[trait_index].array() / se[trait_index].array()).abs();
        pval[trait_index].setZero(term_count);
        for (int i = 0; i < term_count; i++) {
            pval[trait_index][i] = distributions::student_t(df[trait_index], tstat[i], true);
        }
        beta_sum[trait_index] = kvec.dot(beta[trait_index]);
        se_sum[trait_index] = std::sqrt((kvec.transpose() * inv_lhs[trait_index] * kvec * vare[trait_index])(0, 0));
        pval_sum[trait_index] = distributions::student_t(df[trait_index], std::fabs(beta_sum[trait_index] / se_sum[trait_index]), true);
    }

    std::vector<Matrix<Scalar>> beta_jk(3);
    std::vector<Vector<Scalar>> se_jk(3);
    std::vector<Vector<Scalar>> pval_jk(3);
    std::vector<Vector<Scalar>> beta_sum_jk(3);
    std::vector<double> se_sum_jk(3);
    std::vector<double> pval_sum_jk(3);
    Matrix<Scalar> inv_lhsi;
    for (int trait_index = 0; trait_index < 3; trait_index++) {
        beta_jk[trait_index].setZero(n_jk[trait_index], term_count);
        for (unsigned long i = 0; i < n_jk[trait_index]; i++) {
            inv_lhsi = (lhs[trait_index] - lhs_jk[trait_index][i]).inverse();
            beta_jk[trait_index].row(i) = inv_lhsi * (rhs[trait_index] - rhs_jk[trait_index][i]);
        }
        const Vector<Scalar> ones = Vector<Scalar>::Ones(n_jk[trait_index]);
        const Vector<Scalar> beta_mean_jk = beta_jk[trait_index].colwise().mean();
        se_jk[trait_index] = (beta_jk[trait_index] - ones * beta_mean_jk.transpose()).colwise().squaredNorm();
        se_jk[trait_index] *= (n_jk[trait_index] - 1) / static_cast<double>(n_jk[trait_index]);
        se_jk[trait_index] = se_jk[trait_index].array().sqrt();

        beta_sum_jk[trait_index] = beta_jk[trait_index].transpose().colwise().sum();
        beta_sum_jk[trait_index] -= beta_jk[trait_index].col(0);
        const double beta_sum_mean_jk = beta_sum_jk[trait_index].mean();
        se_sum_jk[trait_index] = (beta_sum_jk[trait_index].array() - beta_sum_mean_jk).matrix().squaredNorm();
        se_sum_jk[trait_index] = std::sqrt((n_jk[trait_index] - 1) / static_cast<double>(n_jk[trait_index]) * se_sum_jk[trait_index]);

        const Vector<Scalar> tstat = (beta_mean_jk.array() / se_jk[trait_index].array()).abs();
        pval_jk[trait_index].setZero(term_count);
        for (int i = 0; i < term_count; i++) {
            pval_jk[trait_index][i] = distributions::student_t(df[trait_index], tstat[i], true);
        }
        pval_sum_jk[trait_index] = distributions::student_t(df[trait_index], std::fabs(beta_sum_mean_jk / se_sum_jk[trait_index]), true);
    }

    std::vector<double> r_g(component_count);
    std::vector<double> r_g_se(component_count);
    std::vector<double> r_g_se_jk(component_count);
    double v1 = 0.0, v2 = 0.0, covariance = 0.0;
    double var_v1 = 0.0, var_v2 = 0.0, var_c = 0.0;
    for (int i = 0; i < component_count; i++) {
        v1 = beta[0][i + 1];
        v2 = beta[1][i + 1];
        covariance = beta[2][i + 1];
        var_v1 = se[0][i + 1] * se[0][i + 1];
        var_v2 = se[1][i + 1] * se[1][i + 1];
        var_c = se[2][i + 1] * se[2][i + 1];
        r_g[i] = covariance / std::sqrt(v1 * v2);
        r_g_se[i] = std::sqrt(r_g[i] * r_g[i] * (var_c / (covariance * covariance) + var_v1 / (4 * v1 * v1) + var_v2 / (4 * v2 * v2)));

        const Vector<Scalar> rg_jk = beta_jk[2].col(i + 1).head(minn).array() /
                                     (beta_jk[0].col(i + 1).head(minn).array() * beta_jk[1].col(i + 1).head(minn).array()).sqrt();
        r_g_se_jk[i] = (rg_jk.array() - rg_jk.mean()).matrix().squaredNorm();
        r_g_se_jk[i] = std::sqrt((minn - 1) / static_cast<double>(minn) * r_g_se_jk[i]);
    }
    v1 = beta_sum[0];
    v2 = beta_sum[1];
    covariance = beta_sum[2];
    var_v1 = se_sum[0] * se_sum[0];
    var_v2 = se_sum[1] * se_sum[1];
    var_c = se_sum[2] * se_sum[2];
    const double r_g_sum = covariance / std::sqrt(v1 * v2);
    const double r_g_sum_se = std::sqrt(r_g_sum * r_g_sum * (var_c / (covariance * covariance) + var_v1 / (4 * v1 * v1) + var_v2 / (4 * v2 * v2)));
    const Vector<Scalar> rg_jk = beta_sum_jk[2].head(minn).array() /
                                 (beta_sum_jk[0].head(minn).array() * beta_sum_jk[1].head(minn).array()).sqrt();
    double r_g_sum_se_jk = (rg_jk.array() - rg_jk.mean()).matrix().squaredNorm();
    r_g_sum_se_jk = std::sqrt((minn - 1) / static_cast<double>(minn) * r_g_sum_se_jk);

    LOGGER << "\nJackknife sampling variance/covariance of the estimates of heritability:" << std::endl;
    Matrix<Scalar> beta_g_jk(minn, 3 * component_count);
    int column = 0;
    for (int i = 0; i < component_count; i++) {
        for (int trait_index = 0; trait_index < 3; trait_index++) {
            beta_g_jk.col(column++) = beta_jk[trait_index].col(i + 1);
        }
    }
    const Matrix<Scalar> centered = beta_g_jk.rowwise() - beta_g_jk.colwise().mean();
    Matrix<Scalar> varcov = (centered.adjoint() * centered) / static_cast<double>(minn);
    varcov *= static_cast<double>(minn - 1);
    LOGGER << varcov << std::endl
           << std::endl;

    const std::vector<int> trait_ids = {1, 2, 12};
    const std::vector<std::string> trait_codes = {"V", "V", "C"};
    std::stringstream output;
    output << "\nHE-CP\n";
    output << std::left << std::setw(20) << "Coefficient" << std::setw(16) << "Estimate"
           << std::setw(16) << "SE_OLS" << std::setw(16) << "SE_Jackknife"
           << std::setw(16) << "P_OLS" << std::setw(16) << "P_Jackknife" << std::endl;
    for (int trait_index = 0; trait_index < 3; trait_index++) {
        std::stringstream name;
        name << "Intercept_tr" << trait_ids[trait_index];
        output << std::setw(20) << name.str() << std::setw(16) << beta[trait_index][0]
               << std::setw(16) << se[trait_index][0] << std::setw(16) << se_jk[trait_index][0]
               << std::setw(16) << pval[trait_index][0] << std::setw(16) << pval_jk[trait_index][0] << std::endl;
    }
    for (int i = 1; i < term_count; i++) {
        for (int trait_index = 0; trait_index < 3; trait_index++) {
            std::stringstream name;
            if (component_count == 1) name << trait_codes[trait_index] << "(G)/Vp_tr" << trait_ids[trait_index];
            else name << trait_codes[trait_index] << "(G" << i << ")/Vp_tr" << trait_ids[trait_index];
            output << std::setw(20) << name.str() << std::setw(16) << beta[trait_index][i]
                   << std::setw(16) << se[trait_index][i] << std::setw(16) << se_jk[trait_index][i]
                   << std::setw(16) << pval[trait_index][i] << std::setw(16) << pval_jk[trait_index][i] << std::endl;
        }
    }
    if (component_count > 1) {
        for (int trait_index = 0; trait_index < 3; trait_index++) {
            std::stringstream name;
            name << "Sum of " << trait_codes[trait_index] << "(G)/Vp_tr" << trait_ids[trait_index];
            output << std::setw(20) << name.str() << std::setw(16) << beta_sum[trait_index]
                   << std::setw(16) << se_sum[trait_index] << std::setw(16) << se_sum_jk[trait_index]
                   << std::setw(16) << pval_sum[trait_index] << std::setw(16) << pval_sum_jk[trait_index] << std::endl;
        }
    }
    for (int i = 0; i < component_count; i++) {
        std::stringstream name;
        if (component_count == 1) name << "rG";
        else name << "rG" << i + 1;
        output << std::setw(20) << name.str() << std::setw(16) << r_g[i]
               << std::setw(16) << r_g_se[i] << std::setw(16) << r_g_se_jk[i] << std::endl;
    }
    if (component_count > 1) {
        output << std::setw(20) << "Total rG" << std::setw(16) << r_g_sum
               << std::setw(16) << r_g_sum_se << std::setw(16) << r_g_sum_se_jk << std::endl;
    }
    output << std::setw(20) << "N_tr1" << std::setw(16) << n1 << std::endl;
    output << std::setw(20) << "N_tr2" << std::setw(16) << n2 << std::endl;
    output << std::endl;
    LOGGER << output.str() << std::endl;
    const std::string filename = input.output_prefix_ + ".HEreg";
    std::ofstream file(filename.c_str());
    if (!file) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    file << output.str() << std::endl;
    LOGGER << "Results from Haseman-Elston regression have been saved in [" + filename + "]." << std::endl;
}

template he_bivariate::Layout<float> he_bivariate::align_phenotypes<float>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int,
    const std::vector<std::string>&);
template he_bivariate::Layout<double> he_bivariate::align_phenotypes<double>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int,
    const std::vector<std::string>&);
template void he_bivariate::run<float>(const Input<float>&);
template void he_bivariate::run<double>(const Input<double>&);
