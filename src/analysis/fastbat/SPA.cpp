#include "analysis/fastbat/SPA.h"

#include "analysis/stat/StatLib.h"

#include "infra/matrix_inverse.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

double SPA::k1_adj(double t1, double observed_statistic) {
    if (use_sparse_approximation_) {
        double sum_term = ((non_zero_mu_ * non_zero_genotype_) / ((1.0 - non_zero_mu_) * (-non_zero_genotype_ * t1).exp() + non_zero_mu_)).sum();
        return sum_term + missing_genotype_mu_ + missing_genotype_sigma_ * t1 - observed_statistic;
    } else {
        return ((mu_ * geno_) / ((1.0 - mu_) * (-geno_ * t1).exp() + mu_)).sum() - observed_statistic;
    }
}

double SPA::k2(double t1) {
    if (use_sparse_approximation_) {
        static thread_local Eigen::ArrayXd genot1exp, div21;
        genot1exp.resize(non_zero_genotype_.size());
        div21.resize(non_zero_genotype_.size());
        genot1exp = (-non_zero_genotype_ * t1).exp();
        div21 = (non_zero_binomial_variance_genotype_squared_ * genot1exp) / ((1.0 - non_zero_mu_) * genot1exp + non_zero_mu_).square();
        return ((!div21.isNaN()).select(div21, 0)).sum() + missing_genotype_sigma_;
    } else {
        static thread_local Eigen::ArrayXd genot1exp, div21;
        genot1exp.resize(geno_.size());
        div21.resize(geno_.size());
        genot1exp = (-geno_ * t1).exp();
        div21 = (binomial_variance_genotype_squared_ * genot1exp) / ((1.0 - mu_) * genot1exp + mu_).square();
        return ((!div21.isNaN()).select(div21, 0)).sum();
    }
}

double SPA::korg(double t1) {
    return (1.0 - mu_ + mu_ * (geno_ * t1).exp()).log().sum();
}

inline void SPA::korg_k2(double t1, CumulantValues* ks) {
    if (use_sparse_approximation_) {
        static thread_local Eigen::ArrayXd genot1exp, div21;
        genot1exp.resize(non_zero_genotype_.size());
        div21.resize(non_zero_genotype_.size());
        genot1exp = (-non_zero_genotype_ * t1).exp();
        div21 = (non_zero_binomial_variance_genotype_squared_ * genot1exp) / ((1.0 - non_zero_mu_) * genot1exp + non_zero_mu_).square();
        ks->second_cumulant_ = ((!div21.isNaN()).select(div21, 0)).sum() + missing_genotype_sigma_;
        ks->first_cumulant_ = (1.0 - non_zero_mu_ + non_zero_mu_ / genot1exp).log().sum() + missing_genotype_mu_ * t1 + 0.5 * missing_genotype_sigma_ * t1 * t1;
    } else {
        static thread_local Eigen::ArrayXd genot1exp, div21;
        genot1exp.resize(geno_.size());
        div21.resize(geno_.size());
        genot1exp = (-geno_ * t1).exp();
        div21 = (binomial_variance_genotype_squared_ * genot1exp) / ((1.0 - mu_) * genot1exp + mu_).square();
        ks->second_cumulant_ = ((!div21.isNaN()).select(div21, 0)).sum();
        ks->first_cumulant_ = (1.0 - mu_ + mu_ / genot1exp).log().sum();
    }
}

double SPA::get_saddle_prob(double zeta, double observed_statistic) {
    CumulantValues ks;
    korg_k2(zeta, &ks);
    double first_cumulant = ks.first_cumulant_;
    double second_cumulant = ks.second_cumulant_;
    double pval = 0;
    if (std::isfinite(first_cumulant) && std::isfinite(second_cumulant)) {
        double scaled_diff = zeta * observed_statistic - first_cumulant;
        double root_term = sgn(zeta) * std::sqrt(2.0) * std::sqrt(scaled_diff);
        double wi = 1.0 / root_term;
        double second_term = zeta * std::sqrt(second_cumulant);
        double z_test = root_term + wi * std::log(second_term * wi);
        if (z_test > 0) {
            pval = stat_lib::pnorm(z_test, false);
        } else {
            pval = stat_lib::pnorm(z_test, true);
        }
    }
    return (pval);
}

SPA::RootSearchResult SPA::get_root_k1(double init, double observed_statistic, double thresh, int max_iter) {
    RootSearchResult res;
    if (observed_statistic >= positive_genotype_sum_ || observed_statistic <= negative_genotype_sum_) {
        res.root_ = std::numeric_limits<double>::infinity();
        res.n_iter_ = 0;
        res.b_converge_ = true;
        return (res);
    } else {
        double t1 = init;
        double first_cumulant_value = k1_adj(t1, observed_statistic);
        double prev_jump = std::numeric_limits<double>::infinity();
        int n_iter = 1;
        while (true) {
            double second_cumulant_value = k2(t1);
            double tnew = t1 - first_cumulant_value / second_cumulant_value;
            if (!std::isfinite(tnew)) {
                res.b_converge_ = false;
                break;
            }
            if (std::abs(tnew - t1) <= thresh) {
                res.b_converge_ = true;
                break;
            }
            if (n_iter == max_iter) {
                res.b_converge_ = false;
                break;
            }
            double updated_first_cumulant = k1_adj(tnew, observed_statistic);
            if (sgn(first_cumulant_value) != sgn(updated_first_cumulant)) {
                double abs_tnew_t1 = std::abs(tnew - t1);
                if (abs_tnew_t1 > prev_jump - thresh) {
                    tnew = t1 + sgn(updated_first_cumulant - first_cumulant_value) * prev_jump * 0.5;
                    updated_first_cumulant = k1_adj(tnew, observed_statistic);
                    prev_jump = prev_jump * 0.5;
                } else {
                    prev_jump = abs_tnew_t1;
                }
            }
            n_iter++;
            t1 = tnew;
            first_cumulant_value = updated_first_cumulant;
        }
        res.root_ = t1;
        res.n_iter_ = n_iter;
        return (res);
    }
}

SPA::SPA(const Eigen::VectorXd& initial_mu, double observed_statistic, double qinv, const Eigen::Ref<const Eigen::VectorXd>& rgen, const std::vector<uint32_t>& index) {
    this->mu_ = initial_mu.array();
    sample_count_ = initial_mu.size();
    this->observed_statistic_value_ = observed_statistic;
    this->inverse_observed_statistic_ = qinv;
    this->geno_ = rgen.array();
    positive_genotype_sum_ = 0;
    negative_genotype_sum_ = 0;
    for (int i = 0; i < sample_count_; i++) {
        double tgeno = geno_[i];
        if (tgeno > 0) {
            positive_genotype_sum_ += tgeno;
        } else {
            negative_genotype_sum_ += tgeno;
        }
    }

    binomial_variance_genotype_squared_ = this->mu_ * (1.0 - this->mu_) * geno_.square();

    int n_nz = index.size();
    use_sparse_approximation_ = false;
    if ((double)n_nz / sample_count_ < 0.5) {
        use_sparse_approximation_ = true;
        non_zero_mu_.resize(n_nz);
        non_zero_binomial_variance_genotype_squared_.resize(n_nz);
        non_zero_genotype_.resize(n_nz);
        int cur_index = 0;
        for (int i = 0; i < n_nz; i++) {
            int temp_index = index[i];
            non_zero_mu_[cur_index] = this->mu_[temp_index];
            non_zero_binomial_variance_genotype_squared_[cur_index] = binomial_variance_genotype_squared_[temp_index];
            non_zero_genotype_[cur_index] = geno_[temp_index];
            cur_index++;
        }

        missing_genotype_mu_ = (qinv + observed_statistic) * 0.5 - (non_zero_genotype_ * non_zero_mu_).sum();
        missing_genotype_sigma_ = binomial_variance_genotype_squared_.sum() - non_zero_binomial_variance_genotype_squared_.sum();
    }
}

void SPA::saddle_prob(SPARes* res) {
    RootSearchResult observed_root_result = get_root_k1(0, observed_statistic_value_);
    RootSearchResult inverse_root_result = get_root_k1(0, inverse_observed_statistic_);
    if (observed_root_result.b_converge_ && inverse_root_result.b_converge_) {
        double observed_pvalue = get_saddle_prob(observed_root_result.root_, observed_statistic_value_);
        double inverse_pvalue = get_saddle_prob(inverse_root_result.root_, inverse_observed_statistic_);
        res->adjusted_pvalue_ = std::abs(observed_pvalue) + std::abs(inverse_pvalue);
        res->b_converge_ = true;
    } else {
        res->adjusted_pvalue_ = std::numeric_limits<double>::quiet_NaN();
        res->b_converge_ = false;
    }

    if (res->adjusted_pvalue_ != 0 && res->pval_ / res->adjusted_pvalue_ > 1000) {
        res->adjusted_pvalue_ = res->pval_;
        res->b_converge_ = false;
    }
}
