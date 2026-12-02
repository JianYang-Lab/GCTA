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
    : GenotypeData(std::move(data)), _options(std::move(options)) {
}

void LDWorkflow::run() {
    switch (_options.operation) {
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
    if (_mu.empty()) calcu_mu();

    std::vector<int> matches, targets;
    std::vector<std::string> includeNames;
    for (int i = 0; i < static_cast<int>(_include.size()); i++) {
        includeNames.push_back(_snp_name[_include[i]]);
    }
    match_legacy_ids(_ld_target_snp, includeNames, matches);
    for (int i = 0; i < static_cast<int>(matches.size()); i++) {
        if (matches[i] > -1) targets.push_back(matches[i]);
    }

    LOGGER << "Estimating LD structure..." << std::endl;
    LDSearch::GenotypeReader reader = [this](int index, std::vector<double>& x) { makex(index, x); };
    LDSearch::Input input{targets, _options.windowSize, _options.alpha, _options.includeQ,
                          _include, _chr, _bp, _snp_name, reader};
    LDSearch::writeBlocks(input, _mu, _out);
}

void LDWorkflow::runMeanRsq() {
    check_autosome();
    if (_mu.empty()) calcu_mu();

    const LDScore::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return readGenotypeMatrix(indices, dominance);
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()),
                         _options.adjustLdScore, reader};
    LDScore::write<eigenVector::Scalar>(input, static_cast<int>(_options.windowSize),
                                        _options.rsqCutoff, _options.dominance,
                                        _snp_name, _mu, _out);
}

void LDWorkflow::runMultiSet() {
    check_autosome();
    int i = 0;

    std::ifstream in_snpset_filenames(_options.multiSetFile.c_str());
    if (!in_snpset_filenames) LOGGER.e(0, "cannot open the file [" + _options.multiSetFile + "] to read.");
    std::vector<std::string> snpset_filenaems = GRMMerge::readFileNames(in_snpset_filenames);
    in_snpset_filenames.close();

    int set_num = snpset_filenaems.size();
    LOGGER << "There are " << set_num << " filenames specified in [" + _options.multiSetFile + "]." << std::endl;
    if (set_num < 1) LOGGER.e(0, "no filename found in [" + _options.multiSetFile + "].");

    std::vector<std::vector<std::string>> snplist(set_num);
    for (i = 0; i < set_num; i++) {
        std::ifstream i_snplist(snpset_filenaems[i].c_str());
        if (!i_snplist) LOGGER.e(0, "cannot open the file [" + snpset_filenaems[i] + "] to read.");
        LOGGER << "Reading the list of SNPs from [" + snpset_filenaems[i] + "]." << std::endl;
        snplist[i] = SnpSet::readNameList(i_snplist);
        i_snplist.close();
    }

    const LDMultiScore::Membership membership = LDMultiScore::membership(_snp_name, _include, snplist);
    for (i = 0; i < set_num; i++) {
        LOGGER << membership.matchCounts[i] << " SNPs included from [" << snpset_filenaems[i] << "]. " << std::endl;
    }
    const std::vector<std::vector<bool>>& set_flag = membership.setFlags;

    const LDScore::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return readGenotypeMatrix(indices, dominance);
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()),
                         _options.adjustLdScore, reader};
    LDMultiScore::write<eigenVector::Scalar>(input, static_cast<int>(_options.windowSize),
                                             _options.rsqCutoff, _options.dominance, set_flag,
                                             _snp_name, _mu, _out);
}

void LDWorkflow::runRegion() {
    int i = 0, m = 0;
    std::vector<float> mrsq, snp_num, max_rsq, ldscore;
    std::vector<int> brk_pnt1, brk_pnt2, brk_pnt3;

    if (!_options.regionFile.empty()) {
        std::ifstream ild(_options.regionFile.c_str());
        if (!ild) LOGGER.e(0, "cannot open the file [" + _options.regionFile + "] to read.");

        LOGGER << "Reading per-SNP LD score from [" + _options.regionFile + "] ..." << std::endl;
        LDRegion::Score score = LDRegion::readScore(ild, _options.regionFile);
        _snp_num = score.count;
        _snp_name = std::move(score.snpNames);
        _chr = std::move(score.chromosomes);
        _bp = std::move(score.positions);
        _mu = std::move(score.mu);
        mrsq = std::move(score.meanRsq);
        snp_num = std::move(score.snpNum);
        max_rsq = std::move(score.maxRsq);
        ldscore = std::move(score.ldscore);
        m = score.count;
        LOGGER << "Per-SNP LD score for " << m << " SNPs read from [" + _options.regionFile + "]." << std::endl;

        _include.resize(m);
        for (i = 0; i < m; i++) _include[i] = i;
    } else {
        m = static_cast<int>(_include.size());
        check_autosome();
        const int window_size = static_cast<int>(_options.windowSize);
        LOGGER << "\nCalculating LD score between SNPs (block size of " << window_size / 1000 << "Kb with an overlap of " << window_size / 2000 << "Kb between blocks); LD rsq threshold = " << _options.rsqCutoff << ") ... " << std::endl;
        if (_options.dominance) LOGGER << "(SNP genotypes are coded for dominance effects)" << std::endl;
        getLdBlockPoints(brk_pnt1, brk_pnt2, brk_pnt3, window_size);
        eigenVector mrsq_buf = eigenVector::Zero(m), snp_num_buf = eigenVector::Zero(m), max_rsq_buf = eigenVector::Zero(m);
        accumulateLdBlocks(brk_pnt1, brk_pnt3, mrsq_buf, snp_num_buf, max_rsq_buf, false, _options.rsqCutoff, _options.dominance);
        if (brk_pnt2.size() > 1) accumulateLdBlocks(brk_pnt2, brk_pnt3, mrsq_buf, snp_num_buf, max_rsq_buf, true, _options.rsqCutoff, _options.dominance);
        mrsq.resize(m);
        snp_num.resize(m);
        max_rsq.resize(m);
        ldscore.resize(m);
        for (i = 0; i < m; i++) {
            mrsq[i] = mrsq_buf(i);
            snp_num[i] = snp_num_buf(i);
            max_rsq[i] = max_rsq_buf(i);
            ldscore[i] = 1.0 + mrsq_buf(i) * snp_num_buf(i);
        }
    }

    const LDScore::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return readGenotypeMatrix(indices, dominance);
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()),
                         _options.adjustLdScore, reader};
    LDRegion::write(input, _options.segmentSize, _options.dominance, _snp_name, _mu,
                    mrsq, snp_num, max_rsq, ldscore, _out);
}

void LDWorkflow::runMaxRsq() {
    const LDScore::MatrixReader reader = [this](std::vector<int>& indices, bool dominance) {
        return readGenotypeMatrix(indices, dominance);
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()),
                         _options.adjustLdScore, reader};
    LDMax::write<eigenVector::Scalar>(input, static_cast<int>(_options.windowSize),
                                      _options.rsqCutoff, _options.dominance,
                                      _snp_name, _mu, _out);
}

void LDWorkflow::runPrune() {
    check_autosome();

    unsigned long n = _keep.size(), m = _include.size();
    _geno_mkl = new float[n * m]; // alloc memory to X matrix
    make_XMat_mkl(_geno_mkl);
    std::vector<double> sd_SNP;
    std_XMat_mkl(_geno_mkl, sd_SNP, true);

    std::vector<int> brk_pnt1, brk_pnt2, brk_pnt3;
    getLdBlockPoints(brk_pnt1, brk_pnt2, brk_pnt3, static_cast<int>(_options.windowSize) * 2);

    LDPruning::runLegacy(_geno_mkl, static_cast<int>(n), static_cast<int>(m),
                         brk_pnt1, brk_pnt2, _include, _chr, _options.pruningCutoff, _snp_name, _include, _out,
                         [this](const std::vector<std::string>& rm_snp_name) {
                             update_id_map_rm(rm_snp_name, _snp_name_map, _include);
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
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()),
                         _options.adjustLdScore, reader};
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
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()),
                         _options.adjustLdScore, reader};
    LDScore::accumulate(input, points, limits, meanRsq, snpNum, maxRsq, second, rsqCutoff, dominance);
}
