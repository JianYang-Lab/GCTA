#pragma once

#include "analysis/grm/SparseComponents.h"

#include "data/individual/GenotypeData.h"

#include <cstdint>
#include <string>
#include <vector>

// Terminal driver for the COJO analyses: stepwise, forward and backward model
// selection, conditional analysis on a given SNP list and SBLUP. It takes over
// the genotype data base slice so the conditional models operate on the same
// marker and sample state as the summary statistics they read.
class COJOWorkflow : public GenotypeData {
  public:
    enum class Operation {
        Select,
        Conditional,
        Sblup,
    };

    struct Options {
        Operation operation_ = Operation::Select;
        std::string summary_file_;                 // --cojo-file
        std::string given_snplist_file_;           // --cojo-cond list
        int window_size_ = 10000000;               // --cojo-wind in bp
        double p_cutoff_ = 5e-8;                   // --cojo-p
        double collinearity_ = 0.9;                // --cojo-collinear
        int64_t top_snps_ = -1;                    // --cojo-top-SNPs
        bool joint_only_ = false;                  // --cojo-joint
        bool genomic_control_ = false;             // --cojo-gc
        double genomic_control_value_ = -1;        // --cojo-gc value
        bool actual_genotypes_ = false;            // --cojo-actual-geno
        int selection_algorithm_ = 0;              // 0 stepwise/slct, 1 forward, 2 backward
        double conditional_output_threshold_ = -1; // legacy g_massoc_out_thresh
        double frequency_threshold_ = 0.2;         // legacy freq_thresh
        double sblup_lambda_ = -1;                 // --cojo-sblup value
    };

    COJOWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void run_massoc_slct();
    void run_massoc_cond();
    void run_massoc_sblup();
    void read_fixed_snp(std::string snplistfile, std::string msg, std::vector<int>& pgiven,
                        std::vector<int>& remain);
    void stepwise_slct(std::vector<int>& slct, std::vector<int>& remain, EigenVector& conditional_beta,
                       EigenVector& conditional_se, EigenVector& conditional_p, int algorithm, uint64_t top_snps);
    bool slct_entry(std::vector<int>& slct, std::vector<int>& remain, EigenVector& conditional_beta,
                    EigenVector& conditional_se, EigenVector& conditional_p);
    void slct_stay(std::vector<int>& slct, EigenVector& joint_beta, EigenVector& joint_se,
                   EigenVector& joint_p);
    void massoc_joint(const std::vector<int>& indx, EigenVector& joint_beta, EigenVector& joint_se,
                      EigenVector& joint_p);
    void massoc_cond(const std::vector<int>& slct, const std::vector<int>& remain,
                     EigenVector& conditional_beta, EigenVector& conditional_se, EigenVector& conditional_p);
    bool init_b(const std::vector<int>& indx);
    void init_z(const std::vector<int>& indx);
    bool insert_b_and_z(const std::vector<int>& indx, int insert_indx);
    void erase_b_and_z(const std::vector<int>& indx, int erase_indx);
    void ld_rval(const std::vector<int>& indx, EigenMatrix& rval);
    bool massoc_sblup(double lambda, EigenVector& joint_beta);
    void massoc_slct_output(bool joint_only, std::vector<int>& slct, EigenVector& joint_beta,
                            EigenVector& joint_se, EigenVector& joint_p, EigenMatrix& rval);
    void massoc_cond_output(std::vector<int>& remain, EigenVector& conditional_beta, EigenVector& conditional_se,
                            EigenVector& conditional_p);

    Options options_;
    GenotypeData::SummaryStatistics statistics_;
    bool actual_geno_ = false;
    int window_size_ = 0;
    double p_cutoff_ = 0.0;
    double collinear_ = 0.0;
    int snpnum_backward_ = 0;
    int snpnum_collinear_ = 0;
    EigenSparseMat sample_size_weighted_ld_;
    EigenSparseMat ld_matrix_;
    EigenSparseMat inverse_sample_size_weighted_ld_;
    EigenSparseMat inverse_ld_;
    EigenVector genotype_variance_sample_size_;
    EigenSparseMat sample_size_weighted_reference_ld_;
    EigenSparseMat reference_ld_;
};
