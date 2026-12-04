#pragma once

#include <Eigen/Core>

#include <cstdint>
#include <vector>

struct SPARes {
    double adjusted_pvalue_;
    double pval_;
    double score_;
    bool b_converge_;
};

class SPA {
  public:
    SPA(
        const Eigen::VectorXd& initial_mu,
        double observed_statistic,
        double qinv,
        const Eigen::Ref<const Eigen::VectorXd>& rgen,
        const std::vector<uint32_t>& index);

    void saddle_prob(SPARes* res);

  private:
    double observed_statistic_value_, inverse_observed_statistic_;
    double positive_genotype_sum_, negative_genotype_sum_;
    Eigen::ArrayXd mu_;
    int sample_count_;
    Eigen::ArrayXd binomial_variance_genotype_squared_;
    Eigen::ArrayXd geno_;
    bool use_sparse_approximation_;
    Eigen::ArrayXd non_zero_mu_;
    Eigen::ArrayXd non_zero_binomial_variance_genotype_squared_;
    Eigen::ArrayXd non_zero_genotype_;
    double missing_genotype_mu_;
    double missing_genotype_sigma_;

    double k1_adj(double t1, double observed_statistic);
    double k2(double t1);
    double korg(double t1);

    struct CumulantValues {
        double first_cumulant_;
        double second_cumulant_;
    };
    inline void korg_k2(double t1, CumulantValues* ks);
    double get_saddle_prob(double zeta, double observed_statistic);

    struct RootSearchResult {
        double root_;
        int n_iter_;
        bool b_converge_;
    };
    RootSearchResult get_root_k1(double init, double observed_statistic, double thresh = 0.0001220703, int max_iter = 1000);
};
