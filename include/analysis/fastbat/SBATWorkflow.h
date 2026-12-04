#pragma once

#include "data/individual/GenotypeData.h"

#include <Eigen/Dense>

#include <cmath>
#include <string>
#include <vector>

// Terminal driver for the fastBAT set-based association tests: gene mapping,
// user supplied SNP sets and genomic segments. It takes over the genotype data
// base slice so the genotype readers operate on the same marker and sample
// state as the summary statistics they read.
class SBATWorkflow : public GenotypeData {
  public:
    enum class Operation {
        Gene,
        Set,
        Segment,
    };

    struct Options {
        Operation operation_ = Operation::Gene;
        std::string summary_file_;          // --fastBAT
        std::string gene_annotation_file_;  // --fastBAT-gene-list
        std::string snpset_file_;           // --fastBAT-set-list
        int window_size_ = 50000;           // --fastBAT-wind in bp
        int segment_size_ = 100000;         // --fastBAT-seg in bp
        double ld_cutoff_ = std::sqrt(0.9); // --fastBAT-ld-cutoff (legacy default sqrt(0.9))
        bool write_snpset_ = false;         // --fastBAT-write-snpset
        bool genomic_control_ = false;      // --cojo-gc
        double genomic_control_value_ = -1; // --cojo-gc value
        double frequency_threshold_ = 0.2;  // legacy freq_thresh
    };

    SBATWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void run_gene();
    void run_set();
    void run_segment();
    void segment_blocks(int seg_size, std::vector<std::vector<int>>& snp_set_indx,
                        std::vector<int>& set_chr, std::vector<int>& set_start_bp,
                        std::vector<int>& set_end_bp);
    void calculate_lambda(std::vector<int>& snp_indx, Eigen::VectorXd& eigenval, int& snp_count,
                          double ld_cutoff, std::vector<int>& sub_indx);

    Options options_;
};
