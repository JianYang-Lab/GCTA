#pragma once

#include "individual/GenotypeData.h"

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
        std::string listFile;            // --gwas-adj-pc: target trait first, then PC-loading traits
        std::string pcFile;              // --pc-loading prefix (.eigenval)
        double frequencyThreshold = 0.2; // legacy freq_thresh
        int windowSize = 10000;          // --gwas-adj-pc-wind in Kb
    };

    PCAdjustWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void read_pc_adjust_file();
    void adjust_snp_effect_for_pc(eigenVector& bzy_adj, eigenVector& bzx_hat, eigenVector bzy, eigenVector bxy_hat, int wind_size);

    Options options_;
    std::vector<std::vector<bool>> snp_val_flag_;
    std::vector<std::string> meta_snp_name_;
    std::vector<int> meta_remain_snp_;
    std::map<std::string, int> meta_snp_name_map_;
    std::vector<std::string> meta_snp_a1_;
    std::vector<std::string> meta_snp_a2_;
    eigenMatrix meta_snp_freq_;
    eigenMatrix meta_snp_b_;
    eigenMatrix meta_snp_se_;
    eigenMatrix meta_snp_pval_;
    eigenMatrix meta_snp_n_o_;
    eigenVector meta_vp_trait_;
    double ttl_mk_num_ = 0.0;
    std::vector<double> eigen_value_;
};
