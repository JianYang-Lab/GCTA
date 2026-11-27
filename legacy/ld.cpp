/*
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * Implementations of functions for estimating the LD structure
 *
 * 2010 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */

#include "gcta.h"

#include "analysis/LDMax.h"
#include "analysis/LDMultiScore.h"
#include "analysis/LDPruning.h"
#include "analysis/LDRegion.h"
#include "analysis/LDScore.h"
#include "analysis/LDSearch.h"
#include "analysis/LinearRegression.h"

#include <utility>

void gcta::set_ldscore_adj_flag(bool ldscore_adj){
    _ldscore_adj = ldscore_adj;
}

void gcta::read_LD_target_SNPs(string snplistfile)
{
    // Read snplist file
    _ld_target_snp.clear();
    read_snplist(snplistfile, _ld_target_snp);

    int i = 0, prev_target_snp_num = _ld_target_snp.size(), prev_include_size = _include.size();
    map<string, int> snp_map_buf;
    map<string, int>::iterator iter;
    for (i = 0; i < _snp_num; i++) snp_map_buf.insert(pair<string, int>(_snp_name[i], i));
    for (i = _ld_target_snp.size() - 1; i >= 0; i--) {
        iter = snp_map_buf.find(_ld_target_snp[i]);
        if (iter != snp_map_buf.end()) _snp_name_map.insert(*iter);
        else _ld_target_snp.erase(_ld_target_snp.begin() + i);
    }
    _include.clear();
    for (iter = _snp_name_map.begin(); iter != _snp_name_map.end(); iter++) _include.push_back(iter->second);
    stable_sort(_include.begin(), _include.end());
    if (_ld_target_snp.size() == 0) LOGGER.e(0, "no target SNP is retained to estimate the LD structure.");
    else LOGGER << prev_target_snp_num << " target SNPs are read from [" + snplistfile + "], " << _ld_target_snp.size() << " of which exist in the data." << endl;
}

void gcta::LD_Blocks(int stp, double wind_size, double alpha, bool IncldQ, bool save_ram)
{
    if (_mu.empty()) calcu_mu();

    vector<int> smpl_buf, smpl;
    vector<string> uni_snp;
    for (int i = 0; i < _include.size(); i++) uni_snp.push_back(_snp_name[_include[i]]);
    StrFunc::match(_ld_target_snp, uni_snp, smpl_buf);
    for (int i = 0; i < smpl_buf.size(); i++) {
        if (smpl_buf[i]>-1) smpl.push_back(smpl_buf[i]);
    }

    LOGGER << "Estimating LD structure..." << endl;
    LDSearch::GenotypeReader reader = [this](int index, vector<double> &x) { makex(index, x); };
    LDSearch::Input input{smpl, wind_size, alpha, IncldQ, _include, _chr, _bp, _snp_name, reader};
    LDSearch::writeBlocks(input, _mu, _out);
}

void gcta::EstLD(vector<int> &smpl, double wind_size, vector< vector<string> > &snp, vector< vector<double> > &r, vector<double> &r2, vector<double> &md_r2, vector<double> &max_r2, vector<string> &max_r2_snp, vector<double> &dL, vector<double> &dR, vector<int> &K, vector<string> &L_SNP, vector<string> &R_SNP, double alpha, bool IncldQ)
{
    LDSearch::GenotypeReader reader = [this](int index, vector<double> &x) { makex(index, x); };
    LDSearch::Input input{smpl, wind_size, alpha, IncldQ, _include, _chr, _bp, _snp_name, reader};
    LDSearch::Result result = LDSearch::estimate(input);
    snp = std::move(result.snp);
    r = std::move(result.r);
    r2 = std::move(result.r2);
    md_r2 = std::move(result.mdR2);
    max_r2 = std::move(result.maxR2);
    max_r2_snp = std::move(result.maxR2Snp);
    dL = std::move(result.dL);
    dR = std::move(result.dR);
    K = std::move(result.K);
    L_SNP = std::move(result.leftSnp);
    R_SNP = std::move(result.rightSnp);
}

eigenMatrix gcta::reg(vector<double> &y, vector<double> &x, vector<double> &rst, bool table) {
    return LinearRegression::fit(y, x, rst, table);
}

void gcta::rm_cor_snp(int m, int start, float *rsq, double rsq_cutoff, vector<int> &rm_snp_ID1)
{
    rm_snp_ID1 = LDPruning::correlatedMarkers(m, start, rsq, rsq_cutoff);
}

void gcta::calcu_mean_rsq(int wind_size, double rsq_cutoff, bool dominance_flag)
{
    check_autosome();
    if (_mu.empty()) calcu_mu();

    LDScore::MatrixReader reader = [this](vector<int> &indices, bool dominance) {
        MatrixXf genotypes;
        if(dominance) make_XMat_d_subset(genotypes, indices, true);
        else make_XMat_subset(genotypes, indices, true);
        return genotypes;
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()), _ldscore_adj, reader};
    LDScore::write<eigenVector::Scalar>(input, wind_size, rsq_cutoff, dominance_flag, _snp_name, _mu, _out);
}

void gcta::calcu_ssx_sqrt_i(eigenVector &ssx_sqrt_i)
{
    int i = 0, m = _include.size();
    ssx_sqrt_i.resize(m);
    for (i = 0; i < m; i++){
        ssx_sqrt_i[i] = _geno.col(i).squaredNorm();
        if (ssx_sqrt_i[i] < 1.0e-30) ssx_sqrt_i[i] = 0.0;
        else ssx_sqrt_i[i] = 1.0 / sqrt(ssx_sqrt_i[i]);
    }
}

void gcta::get_ld_blk_pnt(vector<int> &brk_pnt1, vector<int> &brk_pnt2, vector<int> &brk_pnt3, int wind_bp, int wind_snp)
{
    LDScore::MatrixReader reader = [this](vector<int> &indices, bool dominance) {
        MatrixXf genotypes;
        if(dominance) make_XMat_d_subset(genotypes, indices, true);
        else make_XMat_subset(genotypes, indices, true);
        return genotypes;
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()), _ldscore_adj, reader};
    LDScore::Partitions partitions = LDScore::partition(input, wind_bp, wind_snp);
    brk_pnt1 = std::move(partitions.primary);
    brk_pnt2 = std::move(partitions.secondary);
    brk_pnt3 = std::move(partitions.limits);
}

void gcta::calcu_ld_blk(vector<int> &brk_pnt, vector<int> &brk_pnt3, eigenVector &mean_rsq, eigenVector &snp_num, eigenVector &max_rsq, bool second, double rsq_cutoff, bool dominance_flag)
{
    LDScore::MatrixReader reader = [this](vector<int> &indices, bool dominance) {
        MatrixXf genotypes;
        if(dominance) make_XMat_d_subset(genotypes, indices, true);
        else make_XMat_subset(genotypes, indices, true);
        return genotypes;
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()), _ldscore_adj, reader};
    LDScore::accumulate(input, brk_pnt, brk_pnt3, mean_rsq, snp_num, max_rsq, second, rsq_cutoff, dominance_flag);
}

void gcta::calcu_mean_rsq_multiSet(string snpset_filenames_file, int wind_size, double rsq_cutoff, bool dominance_flag)
{
    check_autosome();
    int i = 0,  j = 0, m = _include.size();

    ifstream in_snpset_filenames(snpset_filenames_file.c_str());
    if (!in_snpset_filenames) LOGGER.e(0, "cannot open the file [" + snpset_filenames_file + "] to read.");
    string str_buf;
    vector<string> snpset_filenaems, vs_buf;
    while (getline(in_snpset_filenames, str_buf)) {
        if (!str_buf.empty()) {
            if (StrFunc::split_string(str_buf, vs_buf) == 1) snpset_filenaems.push_back(vs_buf[0]);
        }
    }
    in_snpset_filenames.close();

    int set_num = snpset_filenaems.size();
    LOGGER << "There are " << set_num << " filenames specified in [" + snpset_filenames_file + "]." << endl;
    if (set_num < 1) LOGGER.e(0, "no filename found in [" + snpset_filenames_file + "].");

    vector< vector<string> > snplist(set_num);
    for(i = 0; i < set_num; i++) {
        ifstream i_snplist(snpset_filenaems[i].c_str());
        if (!i_snplist) LOGGER.e(0, "cannot open the file [" + snpset_filenaems[i] + "] to read.");
        LOGGER << "Reading the list of SNPs from [" + snpset_filenaems[i] + "]." << endl;
        while (i_snplist >> str_buf) {
            snplist[i].push_back(str_buf);
            getline(i_snplist, str_buf);
        }
        i_snplist.close();
    }
    vector< vector<bool> > set_flag(set_num);
    for(i = 0; i < set_num; i++){
        set_flag[i].resize(m);
        for(j = 0; j < m; j++) set_flag[i][j] = false;
    }

    map<string, int> snp_map;
    for (i = 0; i < m; i++) snp_map.insert(pair<string, int>(_snp_name[_include[i]], i));
    map<string, int>::iterator iter, end = snp_map.end();
    for(i = 0; i < set_num; i++){
        int snp_count = 0;
        for(j = 0; j < snplist[i].size(); j++){
            iter = snp_map.find(snplist[i][j]);
            if(iter == end) continue;
            set_flag[i][iter->second] = true;
            snp_count++;
        }
        LOGGER << snp_count << " SNPs included from [" << snpset_filenaems[i] << "]. " <<endl;
    }

    LDScore::MatrixReader reader = [this](vector<int> &indices, bool dominance) {
        MatrixXf genotypes;
        if(dominance) make_XMat_d_subset(genotypes, indices, true);
        else make_XMat_subset(genotypes, indices, true);
        return genotypes;
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()), _ldscore_adj, reader};
    LDMultiScore::write<eigenVector::Scalar>(input, wind_size, rsq_cutoff, dominance_flag, set_flag, _snp_name, _mu, _out);
}

void gcta::calcu_ld_blk_multiSet(vector<int> &brk_pnt, vector<int> &brk_pnt3, vector< vector<bool> > &set_flag, vector<eigenVector> &mean_rsq, vector<eigenVector> &snp_num, vector<eigenVector> &max_rsq, bool second, double rsq_cutoff, bool dominance_flag)
{
    LDScore::MatrixReader reader = [this](vector<int> &indices, bool dominance) {
        MatrixXf genotypes;
        if(dominance) make_XMat_d_subset(genotypes, indices, true);
        else make_XMat_subset(genotypes, indices, true);
        return genotypes;
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()), _ldscore_adj, reader};
    LDMultiScore::accumulate(input, brk_pnt, brk_pnt3, set_flag, mean_rsq, snp_num, max_rsq, second, rsq_cutoff, dominance_flag);
}

void gcta::ld_seg(string i_ld_file, int seg_size, int wind_size, double rsq_cutoff, bool dominance_flag)
{
    int i = 0, j = 0, m = 0;
    vector<float> mrsq, snp_num, max_rsq, ldscore;
    vector<int> brk_pnt1, brk_pnt2, brk_pnt3;

    if(!i_ld_file.empty()){
        ifstream ild(i_ld_file.c_str());
        if (!ild) LOGGER.e(0, "cannot open the file [" + i_ld_file + "] to read.");

        string str_buf;
        LOGGER << "Reading per-SNP LD score from [" + i_ld_file + "] ..." << endl;
        getline(ild, str_buf); // get the header
        while(getline(ild, str_buf)){
            if(str_buf.size() > 0) m++;
        }
        ild.close();
        ild.open(i_ld_file.c_str());
        _snp_num = m;
        _snp_name.resize(m);
        _chr.resize(m);
        _bp.resize(m);
        _mu.resize(m);
        mrsq.resize(m);
        snp_num.resize(m);
        max_rsq.resize(m);
        ldscore.resize(m);
        i = 0;
        getline(ild, str_buf); // get the header
        while (ild) {
            ild >> str_buf;
            if (ild.eof() || str_buf.size() < 1) break;
            _snp_name[i] = str_buf;
            if(!(ild >> _chr[i])) LOGGER.e(0, "in the file [" + i_ld_file + "].");
            if(!(ild >> _bp[i])) LOGGER.e(0, "in the file [" + i_ld_file + "].");
            if(!(ild >> _mu[i])) LOGGER.e(0, "in the file [" + i_ld_file + "].");
            _mu[i] *= 2.0;
            if(!(ild >> mrsq[i])) LOGGER.e(0, "in the file [" + i_ld_file + "].");
            if(!(ild >> snp_num[i])) LOGGER.e(0, "in the file [" + i_ld_file + "].");
            if(!(ild >> max_rsq[i])) LOGGER.e(0, "in the file [" + i_ld_file + "].");
            if(!(ild >> ldscore[i])) LOGGER.e(0, "in the file [" + i_ld_file + "].");
            getline(ild, str_buf);
            i++;
        }
        ild.close();
        LOGGER << "Per-SNP LD score for " << m << " SNPs read from [" + i_ld_file + "]." << endl;

        _include.resize(m);
        for(i = 0; i < m; i++) _include[i] = i;
    }
    else {
        m = _include.size();
        check_autosome();
        LOGGER << "\nCalculating LD score between SNPs (block size of " << wind_size / 1000 << "Kb with an overlap of "<<wind_size / 2000<<"Kb between blocks); LD rsq threshold = " << rsq_cutoff << ") ... " << endl;
        if(dominance_flag) LOGGER<<"(SNP genotypes are coded for dominance effects)"<<endl;
        get_ld_blk_pnt(brk_pnt1, brk_pnt2, brk_pnt3, wind_size);
        eigenVector mrsq_buf = eigenVector::Zero(m), snp_num_buf = eigenVector::Zero(m), max_rsq_buf = eigenVector::Zero(m);
        calcu_ld_blk(brk_pnt1, brk_pnt3, mrsq_buf, snp_num_buf, max_rsq_buf, false, rsq_cutoff, dominance_flag);
        if (brk_pnt2.size() > 1) calcu_ld_blk(brk_pnt2, brk_pnt3, mrsq_buf, snp_num_buf, max_rsq_buf, true, rsq_cutoff, dominance_flag);
        mrsq.resize(m);
        snp_num.resize(m);
        max_rsq.resize(m);
        ldscore.resize(m);
        for(i = 0; i < m; i++){
            mrsq[i] = mrsq_buf(i);
            snp_num[i] = snp_num_buf(i);
            max_rsq[i] = max_rsq_buf(i);
            ldscore[i] = 1.0 + mrsq_buf(i) * snp_num_buf(i);
        }
    }

    LDScore::MatrixReader reader = [this](vector<int> &indices, bool dominance) {
        MatrixXf genotypes;
        if(dominance) make_XMat_d_subset(genotypes, indices, true);
        else make_XMat_subset(genotypes, indices, true);
        return genotypes;
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()), _ldscore_adj, reader};
    LDRegion::write(input, seg_size, dominance_flag, _snp_name, _mu, mrsq, snp_num, max_rsq, ldscore, _out);
}

// calculate maximum LD rsq between SNPs
void gcta::calcu_max_ld_rsq(int wind_size, double rsq_cutoff, bool dominance_flag)
{
    LDScore::MatrixReader reader = [this](vector<int> &indices, bool dominance) {
        MatrixXf genotypes;
        if(dominance) make_XMat_d_subset(genotypes, indices, true);
        else make_XMat_subset(genotypes, indices, true);
        return genotypes;
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()), _ldscore_adj, reader};
    LDMax::write<eigenVector::Scalar>(input, wind_size, rsq_cutoff, dominance_flag, _snp_name, _mu, _out);
}

void gcta::get_ld_blk_pnt_max_limit(vector<int> &brk_pnt1, vector<int> &brk_pnt2, vector<int> &brk_pnt3, int wind_bp, int wind_snp)
{
    LDScore::MatrixReader reader = [this](vector<int> &indices, bool dominance) {
        MatrixXf genotypes;
        if(dominance) make_XMat_d_subset(genotypes, indices, true);
        else make_XMat_subset(genotypes, indices, true);
        return genotypes;
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()), _ldscore_adj, reader};
    LDMax::Partitions partitions = LDMax::partition(input, wind_bp, wind_snp);
    brk_pnt1 = std::move(partitions.primary);
    brk_pnt2 = std::move(partitions.secondary);
    brk_pnt3 = std::move(partitions.limits);
}

void gcta::calcu_max_ld_rsq_blk(eigenVector &multi_rsq, eigenVector &multi_rsq_adj, eigenVector &max_rsq, vector<int> &max_pos, vector<int> &brk_pnt, double rsq_cutoff, bool dominance_flag)
{
    LDScore::MatrixReader reader = [this](vector<int> &indices, bool dominance) {
        MatrixXf genotypes;
        if(dominance) make_XMat_d_subset(genotypes, indices, true);
        else make_XMat_subset(genotypes, indices, true);
        return genotypes;
    };
    LDScore::Input input{_include, _chr, _bp, static_cast<int>(_keep.size()), _ldscore_adj, reader};
    LDMax::accumulate(input, brk_pnt, multi_rsq, multi_rsq_adj, max_rsq, max_pos, rsq_cutoff, dominance_flag);
}

bool gcta::bending_eigenval_Xf(VectorXf &eval)
{
    int j = 0;
    double eval_m = eval.mean();
    if (eval.minCoeff() > 0.0) return false;
    double S = 0.0, P = 0.0;
    for (j = 0; j < eval.size(); j++) {
        if (eval[j] >= 0) continue;
        S += eval[j];
        P = -eval[j];
    }
    double W = S * S * 100.0 + 1;
    for (j = 0; j < eval.size(); j++) {
        if (eval[j] >= 0) continue;
        eval[j] = P * (S - eval[j])*(S - eval[j]) / W;
    }
    eval *= eval_m / eval.mean();
    return true;
}

