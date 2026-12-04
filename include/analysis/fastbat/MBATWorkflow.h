#pragma once

#include "data/individual/GenotypeData.h"

#include <Eigen/Dense>

#include <cmath>
#include <string>
#include <vector>

// Terminal driver for the mBAT-combo set-based association tests: gene mapping
// and user supplied SNP sets. It takes over the genotype data base slice so the
// genotype readers operate on the same marker and sample state as the summary
// statistics they read.
class MBATWorkflow : public GenotypeData {
  public:
    enum class Operation {
        Gene,
        Set,
    };

    struct Options {
        Operation operation_ = Operation::Gene;
        std::string summary_file_;          // --mBAT-combo
        std::string gene_annotation_file_;  // --mBAT-gene-list
        std::string snpset_file_;           // --mBAT-set-list
        int window_size_ = 50000;           // --mBAT-wind in bp
        double svd_gamma_ = 0.9;            // --mBAT-svd-gamma
        double ld_cutoff_ = std::sqrt(0.9); // --fastBAT-ld-cutoff (shared with fastBAT)
        bool write_snpset_ = false;         // --mBAT-write-snpset
        bool print_all_p_ = false;          // --mBAT-print-all-p
        bool genomic_control_ = false;      // --cojo-gc
        double genomic_control_value_ = -1; // --cojo-gc value
        double frequency_threshold_ = 0.2;  // legacy freq_thresh
    };

    MBATWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void run_gene();
    void run_set();
    void calculate_lambda(std::vector<int>& snp_indx, Eigen::MatrixXf& rval, Eigen::VectorXd& eigenval, int& snp_count, double ld_cutoff, std::vector<int>& sub_indx);

    Options options_;
};
