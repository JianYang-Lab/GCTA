#ifndef PC_ADJUST_WORKFLOW_H
#define PC_ADJUST_WORKFLOW_H

#include "data/GenotypeData.h"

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
        std::string listFile;              // --gwas-adj-pc: target trait first, then PC-loading traits
        std::string pcFile;                // --pc-loading prefix (.eigenval)
        double frequencyThreshold = 0.2;   // legacy freq_thresh
        int windowSize = 10000;            // --gwas-adj-pc-wind in Kb
    };

    PCAdjustWorkflow(GenotypeData &&data, Options options);

    void run();

private:
    void read_pc_adjust_file();
    void adjust_snp_effect_for_pc(eigenVector &bzy_adj, eigenVector &bzx_hat, eigenVector bzy, eigenVector bxy_hat, int wind_size);

    Options _options;
    std::vector<std::vector<bool>> _snp_val_flag;
    std::vector<std::string> _meta_snp_name;
    std::vector<int> _meta_remain_snp;
    std::map<std::string, int> _meta_snp_name_map;
    std::vector<std::string> _meta_snp_a1;
    std::vector<std::string> _meta_snp_a2;
    eigenMatrix _meta_snp_freq;
    eigenMatrix _meta_snp_b;
    eigenMatrix _meta_snp_se;
    eigenMatrix _meta_snp_pval;
    eigenMatrix _meta_snp_n_o;
    eigenVector _meta_vp_trait;
    double _ttl_mk_num = 0.0;
    std::vector<double> _eigen_value;
};

#endif
