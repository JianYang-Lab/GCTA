#include "analysis/LDWorkflow.h"

#include "analysis/GRMMerge.h"
#include "analysis/LDMax.h"
#include "analysis/LDMultiScore.h"
#include "analysis/LDPruning.h"
#include "analysis/LDRegion.h"
#include "analysis/LDScore.h"
#include "analysis/LDSearch.h"

#include "data/GenotypeData.h"
#include "data/SnpSet.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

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
    switch (options_.operation) {
    case Operation::Blocks:
        runBlocks();
        break;
    case Operation::MeanRsq:
        runMeanRsq();
        break;
    case Operation::MultiSet:
        runMultiSet();
        break;
    case Operation::Region:
        runRegion();
        break;
    case Operation::MaxRsq:
        runMaxRsq();
        break;
    case Operation::Prune:
        runPrune();
        break;
    }
}

void LDWorkflow::runBlocks() {
    if (mu_.empty()) calcu_mu();

    std::vector<int> matches, targets;
    std::vector<std::string> includeNames;
    for (int i = 0; i < static_cast<int>(include_.size()); i++) {
        includeNames.push_back(snp_name_[include_[i]]);
    }
    match_legacy_ids(ld_target_snp_, includeNames, matches);
    for (int i = 0; i < static_cast<int>(matches.size()); i++) {
        if (matches[i] > -1) targets.push_back(matches[i]);
    }

    LOGGER << "Estimating LD structure..." << std::endl;
    LDSearch::GenotypeReader reader = [this](int index, std::vector<double>& genotypes) { makex(index, genotypes); };
    LDSearch::Input input{targets, options_.windowSize, options_.alpha, options_.includeQ,
                          include_, chr_, bp_, snp_name_, reader};
    LDSearch::writeBlocks(input, mu_, out_);
}

void LDWorkflow::runMeanRsq() {
    check_autosome();
    if (mu_.empty()) calcu_mu();

    const LDScore::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return readGenotypeMatrix(indices, dominance);
    };
    LDScore::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                         options_.adjustLdScore, reader};
    LDScore::write<eigenVector::Scalar>(input, static_cast<int>(options_.windowSize),
                                        options_.rsqCutoff, options_.dominance,
                                        snp_name_, mu_, out_);
}

void LDWorkflow::runMultiSet() {
    check_autosome();
    int i = 0;

    std::ifstream in_snpset_filenames(options_.multiSetFile.c_str());
    if (!in_snpset_filenames) LOGGER.e(0, "cannot open the file [" + options_.multiSetFile + "] to read.");
    std::vector<std::string> snpset_filenaems = GRMMerge::readFileNames(in_snpset_filenames);
    in_snpset_filenames.close();

    int set_num = snpset_filenaems.size();
    LOGGER << "There are " << set_num << " filenames specified in [" + options_.multiSetFile + "]." << std::endl;
    if (set_num < 1) LOGGER.e(0, "no filename found in [" + options_.multiSetFile + "].");

    std::vector<std::vector<std::string>> snplist(set_num);
    for (i = 0; i < set_num; i++) {
        std::ifstream i_snplist(snpset_filenaems[i].c_str());
        if (!i_snplist) LOGGER.e(0, "cannot open the file [" + snpset_filenaems[i] + "] to read.");
        LOGGER << "Reading the list of SNPs from [" + snpset_filenaems[i] + "]." << std::endl;
        snplist[i] = SnpSet::readNameList(i_snplist);
        i_snplist.close();
    }

    const LDMultiScore::Membership membership = LDMultiScore::membership(snp_name_, include_, snplist);
    for (i = 0; i < set_num; i++) {
        LOGGER << membership.matchCounts[i] << " SNPs included from [" << snpset_filenaems[i] << "]. " << std::endl;
    }
    const std::vector<std::vector<bool>>& set_flag = membership.setFlags;

    const LDScore::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return readGenotypeMatrix(indices, dominance);
    };
    LDScore::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                         options_.adjustLdScore, reader};
    LDMultiScore::write<eigenVector::Scalar>(input, static_cast<int>(options_.windowSize),
                                             options_.rsqCutoff, options_.dominance, set_flag,
                                             snp_name_, mu_, out_);
}

void LDWorkflow::runRegion() {
    int i = 0, num_snp = 0;
    std::vector<float> mrsq, snp_num, max_rsq, ldscore;
    std::vector<int> brk_pnt1, brk_pnt2, brk_pnt3;

    if (!options_.regionFile.empty()) {
        std::ifstream ild(options_.regionFile.c_str());
        if (!ild) LOGGER.e(0, "cannot open the file [" + options_.regionFile + "] to read.");

        LOGGER << "Reading per-SNP LD score from [" + options_.regionFile + "] ..." << std::endl;
        LDRegion::Score score = LDRegion::readScore(ild, options_.regionFile);
        snp_num_ = score.count;
        snp_name_ = std::move(score.snpNames);
        chr_ = std::move(score.chromosomes);
        bp_ = std::move(score.positions);
        mu_ = std::move(score.mu);
        mrsq = std::move(score.meanRsq);
        snp_num = std::move(score.snpNum);
        max_rsq = std::move(score.maxRsq);
        ldscore = std::move(score.ldscore);
        num_snp = score.count;
        LOGGER << "Per-SNP LD score for " << num_snp << " SNPs read from [" + options_.regionFile + "]." << std::endl;

        include_.resize(num_snp);
        for (i = 0; i < num_snp; i++) include_[i] = i;
    } else {
        num_snp = static_cast<int>(include_.size());
        check_autosome();
        const int window_size = static_cast<int>(options_.windowSize);
        LOGGER << "\nCalculating LD score between SNPs (block size of " << window_size / 1000 << "Kb with an overlap of " << window_size / 2000 << "Kb between blocks); LD rsq threshold = " << options_.rsqCutoff << ") ... " << std::endl;
        if (options_.dominance) LOGGER << "(SNP genotypes are coded for dominance effects)" << std::endl;
        getLdBlockPoints(brk_pnt1, brk_pnt2, brk_pnt3, window_size);
        eigenVector mrsq_buf = eigenVector::Zero(num_snp), snp_num_buf = eigenVector::Zero(num_snp), max_rsq_buf = eigenVector::Zero(num_snp);
        accumulateLdBlocks(brk_pnt1, brk_pnt3, mrsq_buf, snp_num_buf, max_rsq_buf, false, options_.rsqCutoff, options_.dominance);
        if (brk_pnt2.size() > 1) accumulateLdBlocks(brk_pnt2, brk_pnt3, mrsq_buf, snp_num_buf, max_rsq_buf, true, options_.rsqCutoff, options_.dominance);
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

    const LDScore::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return readGenotypeMatrix(indices, dominance);
    };
    LDScore::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                         options_.adjustLdScore, reader};
    LDRegion::write(input, options_.segmentSize, options_.dominance, snp_name_, mu_,
                    mrsq, snp_num, max_rsq, ldscore, out_);
}

void LDWorkflow::runMaxRsq() {
    const LDScore::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return readGenotypeMatrix(indices, dominance);
    };
    LDScore::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                         options_.adjustLdScore, reader};
    LDMax::write<eigenVector::Scalar>(input, static_cast<int>(options_.windowSize),
                                      options_.rsqCutoff, options_.dominance,
                                      snp_name_, mu_, out_);
}

void LDWorkflow::runPrune() {
    check_autosome();

    unsigned long num_indi = keep_.size(), num_snp = include_.size();
    geno_mkl_ = new float[num_indi * num_snp]; // alloc memory to X matrix
    make_XMat_mkl(geno_mkl_);
    std::vector<double> sd_SNP;
    std_XMat_mkl(geno_mkl_, sd_SNP, true);

    std::vector<int> brk_pnt1, brk_pnt2, brk_pnt3;
    getLdBlockPoints(brk_pnt1, brk_pnt2, brk_pnt3, static_cast<int>(options_.windowSize) * 2);

    LDPruning::runLegacy(geno_mkl_, static_cast<int>(num_indi), static_cast<int>(num_snp),
                         brk_pnt1, brk_pnt2, include_, chr_, options_.pruningCutoff, snp_name_, include_, out_,
                         [this](const std::vector<std::string>& rm_snp_name) {
                             update_id_map_rm(rm_snp_name, snp_name_map_, include_);
                         });
}

Eigen::MatrixXf LDWorkflow::readGenotypeMatrix(std::vector<int>& indices, bool dominance) {
    Eigen::MatrixXf genotypes;
    if (dominance) make_XMat_d_subset(genotypes, indices, true);
    else make_XMat_subset(genotypes, indices, true);
    return genotypes;
}

void LDWorkflow::getLdBlockPoints(std::vector<int>& primary, std::vector<int>& secondary,
                                  std::vector<int>& limits, int windowBp, int windowSnp) {
    const LDScore::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return readGenotypeMatrix(indices, dominance);
    };
    LDScore::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                         options_.adjustLdScore, reader};
    LDScore::Partitions partitions = LDScore::partition(input, windowBp, windowSnp);
    primary = std::move(partitions.primary);
    secondary = std::move(partitions.secondary);
    limits = std::move(partitions.limits);
}

void LDWorkflow::accumulateLdBlocks(const std::vector<int>& points, const std::vector<int>& limits,
                                    eigenVector& meanRsq, eigenVector& snpNum, eigenVector& maxRsq,
                                    bool second, double rsqCutoff, bool dominance) {
    const LDScore::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return readGenotypeMatrix(indices, dominance);
    };
    LDScore::Input input{include_, chr_, bp_, static_cast<int>(keep_.size()),
                         options_.adjustLdScore, reader};
    LDScore::accumulate(input, points, limits, meanRsq, snpNum, maxRsq, second, rsqCutoff, dominance);
}
