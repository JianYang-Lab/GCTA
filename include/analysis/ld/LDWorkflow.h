#pragma once

#include "data/individual/GenotypeData.h"

#include "linalg/ExecutionContext.hpp"

#include <Eigen/Dense>

#include <string>
#include <vector>

// Terminal driver for the LD structure analyses: block estimation, single and
// multi-component LD scores, regional LD scores, maximum pairwise LD and
// legacy LD pruning. It takes over the genotype data base slice so the
// genotype readers operate on the same legacy marker and sample state.
class LDWorkflow : public GenotypeData {
  public:
    enum class Operation {
        Blocks,
        MeanRsq,
        MultiSet,
        Region,
        MaxRsq,
        Prune,
    };

    struct Options {
        Operation operation_ = Operation::Blocks;
        int step_ = 10;
        double window_size_ = 0.0;
        double alpha_ = 0.05;
        bool include_q_ = false;
        bool save_ram_ = false;
        double rsq_cutoff_ = 0.0;
        bool dominance_ = false;
        std::string multi_set_file_;
        std::string region_file_;
        int segment_size_ = 100000;
        double pruning_cutoff_ = -1.0;
        bool adjust_ld_score_ = false;
        gcta_linalg::ExecutionContext execution_context_;
    };

    LDWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void run_blocks();
    void run_mean_rsq();
    void run_multi_set();
    void run_region();
    void run_max_rsq();
    void run_prune();

    Eigen::MatrixXf read_genotype_matrix(std::vector<int>& indices, bool dominance);
    void get_ld_block_points(std::vector<int>& primary, std::vector<int>& secondary,
                             std::vector<int>& limits, int window_bp, int window_snp = 0);
    void accumulate_ld_blocks(const std::vector<int>& points, const std::vector<int>& limits,
                              EigenVector& mean_rsq, EigenVector& snp_num, EigenVector& max_rsq,
                              bool second, double rsq_cutoff, bool dominance);

    Options options_;
};
