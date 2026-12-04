#pragma once

#include "data/individual/GenotypeData.h"

#include <map>
#include <string>
#include <vector>

// Terminal driver for --gwas-adj-pc: adjusts the marginal SNP effects of a
// target trait for the loadings of the leading principal components. It takes
// over the genotype data base slice so the reference allele frequencies and the
// genotypes used by the adjustment match the summary statistics it reads.
class PCAdjustWorkflow : public GenotypeData {
  public:
    struct Options {
        std::string list_file_;            // --gwas-adj-pc: target trait first, then PC-loading traits
        std::string pc_file_;              // --pc-loading prefix (.eigenval)
        double frequency_threshold_ = 0.2; // legacy freq_thresh
        int window_size_ = 10000;          // --gwas-adj-pc-wind in Kb
    };

    PCAdjustWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void read_pc_adjust_file();
    void adjust_snp_effect_for_pc(EigenVector& bzy_adj, EigenVector& bzx_hat, EigenVector bzy, EigenVector bxy_hat, int wind_size);

    Options options_;
    std::vector<std::vector<bool>> snp_val_flag_;
    std::vector<std::string> meta_snp_name_;
    std::vector<int> meta_remain_snp_;
    std::map<std::string, int> meta_snp_name_map_;
    std::vector<std::string> meta_snp_a1_;
    std::vector<std::string> meta_snp_a2_;
    EigenMatrix meta_snp_freq_;
    EigenMatrix meta_snp_b_;
    EigenMatrix meta_snp_se_;
    EigenMatrix meta_snp_pval_;
    EigenMatrix meta_snp_n_o_;
    EigenVector meta_vp_trait_;
    double ttl_mk_num_ = 0.0;
    std::vector<double> eigen_value_;
};
