#include "analysis/ld/LDWorkflow.h"

#include "analysis/grm/GRMMerge.h"
#include "analysis/ld/LDMax.h"
#include "analysis/ld/LDMultiScore.h"
#include "analysis/ld/LDPruning.h"
#include "analysis/ld/LDRegion.h"
#include "analysis/ld/LDScore.h"
#include "analysis/ld/LDSearch.h"

#include "data/individual/GenotypeData.h"
#include "data/individual/SnpSet.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <fstream>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

LDWorkflow::LDWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void LDWorkflow::run() {
    switch (options_.operation_) {
    case Operation::Blocks:
        run_blocks();
        break;
    case Operation::MeanRsq:
        run_mean_rsq();
        break;
    case Operation::MultiSet:
        run_multi_set();
        break;
    case Operation::Region:
        run_region();
        break;
    case Operation::MaxRsq:
        run_max_rsq();
        break;
    case Operation::Prune:
        run_prune();
        break;
    }
}

void LDWorkflow::run_blocks() {
    if (mu_.empty()) calcu_mu();

    std::vector<int> matches, targets;
    std::vector<std::string> include_names;
    for (int index : include_) {
        include_names.push_back(snp_name_[index]);
    }
    lookup_indices(ld_target_snp_, include_names, matches);
    for (int match : matches) {
        if (match > -1) targets.push_back(match);
    }

    LOGGER << "Estimating LD structure..." << std::endl;
    ld_search::GenotypeReader reader = [this](int index, std::vector<double>& genotypes) { makex(index, genotypes); };
    ld_search::Input input{targets, options_.window_size_, options_.alpha_, options_.include_q_,
                           include_, chr_, bp_, snp_name_, reader};
    ld_search::write_blocks(input, mu_, out_);
}

void LDWorkflow::run_mean_rsq() {
    check_autosome();
    if (mu_.empty()) calcu_mu();

    const ld_score::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return read_genotype_matrix(indices, dominance);
    };
    ld_score::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                          options_.adjust_ld_score_, reader};
    ld_score::write<EigenVector::Scalar>(input, static_cast<int>(options_.window_size_),
                                         options_.rsq_cutoff_, options_.dominance_,
                                         snp_name_, mu_, out_);
}

void LDWorkflow::run_multi_set() {
    check_autosome();
    int i = 0;

    std::ifstream in_snpset_filenames(options_.multi_set_file_.c_str());
    if (!in_snpset_filenames) LOGGER.e(0, "cannot open the file [" + options_.multi_set_file_ + "] to read.");
    std::vector<std::string> snpset_filenaems = grm_merge::read_file_names(in_snpset_filenames);
    in_snpset_filenames.close();

    int set_num = snpset_filenaems.size();
    LOGGER << "There are " << set_num << " filenames specified in [" + options_.multi_set_file_ + "]." << std::endl;
    if (set_num < 1) LOGGER.e(0, "no filename found in [" + options_.multi_set_file_ + "].");

    std::vector<std::vector<std::string>> snplist(set_num);
    for (i = 0; i < set_num; i++) {
        std::ifstream i_snplist(snpset_filenaems[i].c_str());
        if (!i_snplist) LOGGER.e(0, "cannot open the file [" + snpset_filenaems[i] + "] to read.");
        LOGGER << "Reading the list of SNPs from [" + snpset_filenaems[i] + "]." << std::endl;
        snplist[i] = snp_set::read_name_list(i_snplist);
        i_snplist.close();
    }

    const ld_multi_score::Membership membership = ld_multi_score::membership(snp_name_, include_, snplist);
    for (i = 0; i < set_num; i++) {
        LOGGER << membership.match_counts_[i] << " SNPs included from [" << snpset_filenaems[i] << "]. " << std::endl;
    }
    const std::vector<std::vector<bool>>& set_flag = membership.set_flags_;

    const ld_score::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return read_genotype_matrix(indices, dominance);
    };
    ld_score::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                          options_.adjust_ld_score_, reader};
    ld_multi_score::write<EigenVector::Scalar>(input, static_cast<int>(options_.window_size_),
                                               options_.rsq_cutoff_, options_.dominance_, set_flag,
                                               snp_name_, mu_, out_);
}

void LDWorkflow::run_region() {
    int i = 0, num_snp = 0;
    std::vector<float> mrsq, snp_num, max_rsq, ldscore;
    std::vector<int> brk_pnt1, brk_pnt2, brk_pnt3;

    if (!options_.region_file_.empty()) {
        std::ifstream ild(options_.region_file_.c_str());
        if (!ild) LOGGER.e(0, "cannot open the file [" + options_.region_file_ + "] to read.");

        LOGGER << "Reading per-SNP LD score from [" + options_.region_file_ + "] ..." << std::endl;
        ld_region::Score score = ld_region::read_score(ild, options_.region_file_);
        snp_num_ = score.count_;
        snp_name_ = std::move(score.snp_names_);
        chr_ = std::move(score.chromosomes_);
        bp_ = std::move(score.positions_);
        mu_ = std::move(score.mu_);
        mrsq = std::move(score.mean_rsq_);
        snp_num = std::move(score.snp_num_);
        max_rsq = std::move(score.max_rsq_);
        ldscore = std::move(score.ldscore_);
        num_snp = score.count_;
        LOGGER << "Per-SNP LD score for " << num_snp << " SNPs read from [" + options_.region_file_ + "]." << std::endl;

        include_.resize(num_snp);
        for (i = 0; i < num_snp; i++) include_[i] = i;
    } else {
        num_snp = static_cast<int>(include_.size());
        check_autosome();
        const auto window_size = static_cast<int>(options_.window_size_);
        LOGGER << "\nCalculating LD score between SNPs (block size of " << window_size / 1000 << "Kb with an overlap of " << window_size / 2000 << "Kb between blocks); LD rsq threshold = " << options_.rsq_cutoff_ << ") ... " << std::endl;
        if (options_.dominance_) LOGGER << "(SNP genotypes are coded for dominance effects)" << std::endl;
        get_ld_block_points(brk_pnt1, brk_pnt2, brk_pnt3, window_size);
        EigenVector mrsq_buf = EigenVector::Zero(num_snp), snp_num_buf = EigenVector::Zero(num_snp), max_rsq_buf = EigenVector::Zero(num_snp);
        accumulate_ld_blocks(brk_pnt1, brk_pnt3, mrsq_buf, snp_num_buf, max_rsq_buf, false, options_.rsq_cutoff_, options_.dominance_);
        if (brk_pnt2.size() > 1) accumulate_ld_blocks(brk_pnt2, brk_pnt3, mrsq_buf, snp_num_buf, max_rsq_buf, true, options_.rsq_cutoff_, options_.dominance_);
        mrsq.resize(num_snp);
        snp_num.resize(num_snp);
        max_rsq.resize(num_snp);
        ldscore.resize(num_snp);
        for (i = 0; i < num_snp; i++) {
            mrsq[i] = mrsq_buf(i);
            snp_num[i] = snp_num_buf(i);
            max_rsq[i] = max_rsq_buf(i);
            ldscore[i] = 1.0 + mrsq_buf(i) * snp_num_buf(i);
        }
    }

    const ld_score::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return read_genotype_matrix(indices, dominance);
    };
    ld_score::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                          options_.adjust_ld_score_, reader};
    ld_region::write(input, options_.segment_size_, options_.dominance_, snp_name_, mu_,
                     mrsq, snp_num, max_rsq, ldscore, out_);
}

void LDWorkflow::run_max_rsq() {
    const ld_score::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return read_genotype_matrix(indices, dominance);
    };
    ld_score::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                          options_.adjust_ld_score_, reader};
    ld_max::write<EigenVector::Scalar>(input, static_cast<int>(options_.window_size_),
                                       options_.rsq_cutoff_, options_.dominance_,
                                       snp_name_, mu_, out_);
}

void LDWorkflow::run_prune() {
    check_autosome();

    unsigned long num_indi = keep_.size(), num_snp = include_.size();
    std::vector<float> genotypes(num_indi * num_snp);
    make_x_mat_mkl(genotypes.data());
    std::vector<double> sd_snp;
    std_x_mat_mkl(genotypes.data(), sd_snp, true);

    std::vector<int> brk_pnt1, brk_pnt2, brk_pnt3;
    get_ld_block_points(brk_pnt1, brk_pnt2, brk_pnt3, static_cast<int>(options_.window_size_) * 2);

    ld_pruning::run_legacy(genotypes.data(), static_cast<int>(num_indi), static_cast<int>(num_snp),
                           brk_pnt1, brk_pnt2, include_, chr_, options_.pruning_cutoff_, snp_name_, include_, out_,
                           [this](const std::vector<std::string>& rm_snp_name) {
                               update_id_map_rm(rm_snp_name, snp_name_map_, include_);
                           });
}

Eigen::MatrixXf LDWorkflow::read_genotype_matrix(std::vector<int>& indices, bool dominance) {
    Eigen::MatrixXf genotypes;
    if (dominance) make_x_mat_d_subset(genotypes, indices, true);
    else make_x_mat_subset(genotypes, indices, true);
    return genotypes;
}

void LDWorkflow::get_ld_block_points(std::vector<int>& primary, std::vector<int>& secondary,
                                     std::vector<int>& limits, int window_bp, int window_snp) {
    const ld_score::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return read_genotype_matrix(indices, dominance);
    };
    ld_score::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                          options_.adjust_ld_score_, reader};
    ld_score::Partitions partitions = ld_score::partition(input, window_bp, window_snp);
    primary = std::move(partitions.primary_);
    secondary = std::move(partitions.secondary_);
    limits = std::move(partitions.limits_);
}

void LDWorkflow::accumulate_ld_blocks(const std::vector<int>& points, const std::vector<int>& limits,
                                      EigenVector& mean_rsq, EigenVector& snp_num, EigenVector& max_rsq,
                                      bool second, double rsq_cutoff, bool dominance) {
    const ld_score::MatrixReader reader = [this](std::vector<int>& indices, bool use_dominance) {
        return read_genotype_matrix(indices, use_dominance);
    };
    ld_score::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                          options_.adjust_ld_score_, reader};
    ld_score::accumulate(input, points, limits, mean_rsq, snp_num, max_rsq, second, rsq_cutoff, dominance);
}
