#include "analysis/mendelian_randomization/MTCOJO.h"

#include "analysis/mendelian_randomization/MRAnalysis.h"
#include "analysis/stat/Distributions.h"
#include "analysis/stat/StatLib.h"

#include "data/summary/SummaryData.h"

#include "infra/Logger.h"
#include "infra/zfstream.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

constexpr double EPS = 1e-6;

bool file_exists(std::string filestr) {
    if (FILE* input_file = fopen(filestr.c_str(), "r")) {
        fclose(input_file);
        return true;
    } else return false;
}

void remove_element(EigenVector& vector, int index_to_remove) {
    int num_elements = vector.size() - 1;

    if (index_to_remove < num_elements)
        vector.segment(index_to_remove, num_elements - index_to_remove) = vector.segment(index_to_remove + 1, num_elements - index_to_remove);

    vector.conservativeResize(num_elements);
}

void remove_row(EigenMatrix& matrix, int row_to_remove) {
    int num_rows = matrix.rows() - 1;
    int num_cols = matrix.cols();

    if (row_to_remove < num_rows)
        matrix.block(row_to_remove, 0, num_rows - row_to_remove, num_cols) = matrix.block(row_to_remove + 1, 0, num_rows - row_to_remove, num_cols);

    matrix.conservativeResize(num_rows, num_cols);
}

void remove_column(EigenMatrix& matrix, int col_to_remove) {
    int num_rows = matrix.rows();
    int num_cols = matrix.cols() - 1;

    if (col_to_remove < num_cols)
        matrix.block(0, col_to_remove, num_rows, num_cols - col_to_remove) = matrix.block(0, col_to_remove + 1, num_rows, num_cols - col_to_remove);

    matrix.conservativeResize(num_rows, num_cols);
}

std::vector<std::string> MRAnalysis::remove_bad_snps(std::vector<std::string> snp_name, std::vector<int> snp_remain, std::vector<std::vector<bool>> snp_flag, std::vector<std::vector<std::string>>& snp_a1, std::vector<std::vector<std::string>>& snp_a2, EigenMatrix& snp_freq,
                                                     EigenMatrix& snp_b, EigenMatrix snp_se, EigenMatrix snp_pval, EigenMatrix snp_n, std::map<std::string, int> plink_snp_name_map, std::vector<std::string> snp_ref_a1, std::vector<std::string> snp_ref_a2,
                                                     int ntarget, int ncovar, std::string outfile_name) {
    int i = 0, j = 0, nsnp = snp_remain.size(), npheno = ntarget + ncovar;
    double snp_freq_bak = 0.0;
    std::string snp_a1_bak = "", snp_a2_bak = "";
    std::vector<std::string> badsnps;
    std::vector<int> bad_indx;
    std::map<std::string, int>::iterator iter;
    std::vector<std::vector<bool>> flip_flag(npheno);

    for (i = 0; i < npheno; i++) {
        flip_flag[i].resize(nsnp);
        for (j = 0; j < nsnp; j++) flip_flag[i][j] = false;
    }

    for (i = 0; i < nsnp; i++) {
        bool iter_flag = true;
        int snpindx = -9;
        std::vector<std::string> allelebuf;
        // Choose a SNP
        iter = plink_snp_name_map.find(snp_name[snp_remain[i]]);
        if (iter != plink_snp_name_map.end()) snpindx = iter->second;
        // Alleles
        if (snpindx >= 0) {
            allelebuf.push_back(snp_ref_a1[snpindx]);
            allelebuf.push_back(snp_ref_a2[snpindx]);
        } else {
            for (j = 0; j < npheno; j++) {
                if (snp_flag[j][snp_remain[i]]) {
                    allelebuf.push_back(snp_a1[j][snp_remain[i]]);
                    allelebuf.push_back(snp_a2[j][snp_remain[i]]);
                    break;
                }
            }
        }

        snp_a1_bak = allelebuf[0];
        snp_a2_bak = allelebuf[1];
        for (j = 0; j < npheno; j++) {
            if (!snp_flag[j][snp_remain[i]]) continue;
            // Alleles
            allelebuf.push_back(snp_a1[j][snp_remain[i]]);
            allelebuf.push_back(snp_a2[j][snp_remain[i]]);
            // Removing SNPs with missing value
            if (std::isnan(snp_b(snp_remain[i], j)) || std::isnan(snp_se(snp_remain[i], j)) || std::isnan(snp_pval(snp_remain[i], j)) || std::isnan(snp_n(snp_remain[i], j))) {
                iter_flag = false;
                break;
            }
            // Removing SNPs with extremely small SE
            if (snp_se(snp_remain[i], j) < EPS) {
                iter_flag = false;
                break;
            }
            // Alignment of b
            if (iter_flag && (allelebuf[0] != snp_a1[j][snp_remain[i]])) {
                snp_b(snp_remain[i], j) = -1 * snp_b(snp_remain[i], j);
                if (!std::isnan(snp_freq(snp_remain[i], j)))
                    snp_freq(snp_remain[i], j) = 1 - snp_freq(snp_remain[i], j);
                std::swap(snp_a1[j][snp_remain[i]], snp_a2[j][snp_remain[i]]);
            }
            snp_freq_bak = snp_freq(snp_remain[i], j);
        }

        // Remove SNPs with multiple alleles
        std::stable_sort(allelebuf.begin(), allelebuf.end());
        allelebuf.erase(std::unique(allelebuf.begin(), allelebuf.end()), allelebuf.end());
        if (allelebuf.size() != 2) iter_flag = false;
        // Collect bad SNPs
        if (iter_flag == false) {
            badsnps.push_back(snp_name[snp_remain[i]]);
        }

        // update the estimates for the first phenotype
        if (!snp_flag[0][snp_remain[i]]) {
            snp_a1[0][snp_remain[i]] = snp_a1_bak;
            snp_a2[0][snp_remain[i]] = snp_a2_bak;
            snp_freq(snp_remain[i], 0) = snp_freq_bak;
        }
    }

    if (!badsnps.empty()) {
        std::string badsnpfile = outfile_name + ".badsnps", strbuf = "";
        std::ofstream obadsnp(badsnpfile.c_str());
        if (!obadsnp) LOGGER.e(0, "cannot open file [" + badsnpfile + "] to write bad SNPs.");
        int nbadsnps = badsnps.size();
        for (i = 0; i < nbadsnps; i++)
            obadsnp << badsnps[i] << std::endl;
        obadsnp.close();
        LOGGER.i(0, std::to_string(nbadsnps) + " SNPs have missing value or mismatched alleles. These SNPs have been saved in [" + badsnpfile + "].");
    }

    std::stable_sort(badsnps.begin(), badsnps.end());
    return badsnps;
}

std::vector<std::string> MRAnalysis::remove_freq_diff_snps(std::vector<std::string> meta_snp_name, std::vector<int> meta_snp_remain, std::map<std::string, int> snp_name_map, std::vector<double> ref_freq, EigenMatrix meta_freq, std::vector<std::vector<bool>> snp_flag, int ntrait, double freq_thresh, std::string outfile_name) {
    int i = 0, nsnp = meta_snp_remain.size(), nsnp_ttl = meta_snp_remain.size();
    std::string snpbuf = "";
    std::vector<std::string> afsnps;
    std::map<std::string, int>::iterator iter_ref;

    for (i = 0; i < nsnp; i++) {
        int refsnp_index = 0;
        std::vector<double> snpfreq;

        // AF from the reference sample
        snpbuf = meta_snp_name[meta_snp_remain[i]];
        iter_ref = snp_name_map.find(snpbuf);
        if (iter_ref != snp_name_map.end()) {
            refsnp_index = iter_ref->second;
            snpfreq.push_back(ref_freq[refsnp_index] / 2);
        }

        // AF from the GWAS summary
        int j = 0;
        for (j = 0; j < ntrait; j++) {
            if (!snp_flag[j][meta_snp_remain[i]]) continue;
            if (std::isnan(meta_freq(meta_snp_remain[i], j))) continue;
            snpfreq.push_back(meta_freq(meta_snp_remain[i], j));
        }

        // Test the difference
        int t1 = 0, t2 = 0, nsnp_test = snpfreq.size();
        double max_freq_dev = 0.0, freq_dev = 0.0;
        for (t1 = 0; t1 < nsnp_test - 1; t1++) {
            for (t2 = t1 + 1; t2 < nsnp_test; t2++) {
                freq_dev = fabs(snpfreq[t1] - snpfreq[t2]);
                if (max_freq_dev < freq_dev) max_freq_dev = freq_dev;
            }
        }
        if (max_freq_dev > freq_thresh) afsnps.push_back(snpbuf);
    }

    if (!afsnps.empty()) {
        std::string afsnpfile = outfile_name + ".freq.badsnps", strbuf = "";
        std::ofstream oafsnp(afsnpfile.c_str());
        if (!oafsnp) LOGGER.e(0, "cannot open file [" + afsnpfile + "] to write bad SNPs.");
        int nafsnps = afsnps.size();
        for (i = 0; i < nafsnps; i++) oafsnp << afsnps[i] << std::endl;
        oafsnp.close();
        LOGGER.i(0, std::to_string(nafsnps) + " SNP(s) have large difference of allele frequency between the GWAS summary data and the reference sample. These SNPs have been saved in [" + afsnpfile + "].");
        if (nafsnps > nsnp_ttl * 0.05)
            LOGGER.e(0, "there are too many SNPs that have large difference in allele frequency. Please check the GWAS summary data.");
    }
    return (afsnps);
}

std::vector<std::string> MRAnalysis::remove_mono_snps(std::map<std::string, int> snp_name_map, std::vector<double> ref_snpfreq, std::string outfile_name) {
    int i = 0, n_raresnp = 0;
    std::vector<std::string> afsnps;
    std::map<std::string, int>::iterator iter;

    for (iter = snp_name_map.begin(); iter != snp_name_map.end(); iter++) {
        double af = ref_snpfreq[iter->second] / 2;
        if (af > 0.5) af = 1.0 - af;
        if (stat_lib::nearly_equal(af, 0.0)) afsnps.push_back(iter->first);
        if (af < 0.01) n_raresnp++;
    }

    if (n_raresnp > 0) LOGGER.w(0, "There are " + std::to_string(n_raresnp) + " SNPs with MAF < 0.01 in the reference sample.");

    if (!afsnps.empty()) {
        std::string afsnpfile = outfile_name + ".mono.badsnps", strbuf = "";
        std::ofstream oafsnp(afsnpfile.c_str());
        if (!oafsnp) LOGGER.e(0, "cannot open file [" + afsnpfile + "] to write bad SNPs.");
        int nafsnps = afsnps.size();
        for (i = 0; i < nafsnps; i++) oafsnp << afsnps[i] << std::endl;
        oafsnp.close();
        LOGGER.i(0, std::to_string(nafsnps) + " monomorphic SNP(s) have been saved in [" + afsnpfile + "].");
    }

    return (afsnps);
}

std::vector<std::string> MRAnalysis::filter_meta_snp_pval(std::vector<std::string> snp_name, std::vector<int> remain_snp_indx, EigenMatrix snp_pval, int start_indx, int end_indx, std::vector<std::vector<bool>> snp_flag, double pval_thresh) {

    int i = 0, j = 0, num_remain_snp = remain_snp_indx.size();
    std::vector<std::string> kpsnps;

    for (i = 0; i < num_remain_snp; i++) {
        for (j = start_indx; j < end_indx; j++) {
            if ((snp_pval(remain_snp_indx[i], j) < pval_thresh) && (snp_flag[j][remain_snp_indx[i]])) {
                kpsnps.push_back(snp_name[remain_snp_indx[i]]);
                break;
            }
        }
    }
    return kpsnps;
}

int MRAnalysis::read_mtcojofile(std::string mtcojolist_file, double gwas_thresh, int nsnp_gsmr) {

    int ncovar = 0, i = 0, j = 0;
    std::string target_pheno_file = "";
    std::vector<std::string> covar_pheno_file, snplist;

    std::map<std::string, int>::iterator iter;

    // Read the summary data
    LOGGER.i(0, "\nReading GWAS summary data from [" + mtcojolist_file + "] ...");
    // Read the file list for mtCOJO analysis
    covar_pheno_name_.clear();
    meta_smpl_prev_.clear();
    meta_popu_prev_.clear();
    read_metafile_list(mtcojolist_file, target_pheno_name_, target_pheno_file, covar_pheno_name_, covar_pheno_file, meta_popu_prev_, meta_smpl_prev_);

    // Read the SNPs
    // Covariates
    std::map<std::string, int> gws_snp_name_map;
    ncovar = covar_pheno_name_.size();
    for (i = 0; i < ncovar; i++) {
        if (covar_pheno_file[i].substr(covar_pheno_file[i].length() - 3, 3) != ".gz")
            snplist = read_snp_metafile_txt(covar_pheno_file[i], gws_snp_name_map, -9);
        else
            snplist = read_snp_metafile_gz(covar_pheno_file[i], gws_snp_name_map, -9);
        if (i == 0) init_meta_snp_map(snplist, meta_snp_name_map_, meta_snp_name_, meta_remain_snp_);
        else update_meta_snp_map(snplist, meta_snp_name_map_, meta_snp_name_, meta_remain_snp_, true);
    }

    // Target trait
    if (target_pheno_file.substr(target_pheno_file.length() - 3, 3) != ".gz")
        snplist = read_snp_metafile_txt(target_pheno_file, gws_snp_name_map, -9);
    else
        snplist = read_snp_metafile_gz(target_pheno_file, gws_snp_name_map, -9);
    mr::update_id_map_kp(snplist, meta_snp_name_map_, meta_remain_snp_);

    // Initialization of variables
    int nsnp = meta_snp_name_map_.size();
    EigenMatrix snp_freq;
    std::vector<std::vector<std::string>> snp_a1, snp_a2;

    init_gwas_variable(snp_a1, snp_a2, snp_freq, meta_snp_b_, meta_snp_se_, meta_snp_pval_, meta_snp_n_o_, ncovar + 1, nsnp);

    // reset SNP variables
    update_meta_snp(meta_snp_name_map_, meta_snp_name_, meta_remain_snp_);
    LOGGER.i(0, std::to_string(nsnp) + " SNPs in common between the target trait and the covariate trait(s).");
    // Read the meta analysis
    EigenVector snp_freq_buf(nsnp), snp_b_buf(nsnp), snp_se_buf(nsnp), snp_pval_buf(nsnp), snp_n_buf(nsnp);

    meta_vp_trait_.resize(ncovar + 1);
    snp_val_flag_.clear();
    snp_val_flag_.resize(ncovar + 1);
    for (i = 0; i < ncovar + 1; i++) {
        snp_val_flag_[i].resize(nsnp);
        for (j = 0; j < nsnp; j++) snp_val_flag_[i][j] = false;
    }

    // Target trait
    if (target_pheno_file.substr(target_pheno_file.length() - 3, 3) != ".gz")
        meta_vp_trait_(0) = read_single_metafile_txt(target_pheno_file, meta_snp_name_map_, snp_a1[0], snp_a2[0], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, snp_val_flag_[0]);
    else meta_vp_trait_(0) = read_single_metafile_gz(target_pheno_file, meta_snp_name_map_, snp_a1[0], snp_a2[0], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, snp_val_flag_[0]);
    if (meta_vp_trait_(0) < 0) LOGGER.e(0, "negative phenotypic variance of the target trait, " + covar_pheno_name_[0] + ".");

    snp_freq.col(0) = snp_freq_buf;
    meta_snp_b_.col(0) = snp_b_buf;
    meta_snp_se_.col(0) = snp_se_buf;
    meta_snp_pval_.col(0) = snp_pval_buf;
    meta_snp_n_o_.col(0) = snp_n_buf;

    // Covariates
    for (i = 0; i < ncovar; i++) {
        if (covar_pheno_file[i].substr(covar_pheno_file[i].length() - 3, 3) != ".gz")
            meta_vp_trait_(i + 1) = read_single_metafile_txt(covar_pheno_file[i], meta_snp_name_map_, snp_a1[i + 1], snp_a2[i + 1], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, snp_val_flag_[i + 1]);
        else meta_vp_trait_(i + 1) = read_single_metafile_gz(covar_pheno_file[i], meta_snp_name_map_, snp_a1[i + 1], snp_a2[i + 1], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, snp_val_flag_[i + 1]);
        if (meta_vp_trait_(i + 1) < 0) LOGGER.e(0, "negative phenotypic variance of the covariate #" + std::to_string(i + 1) + ", " + covar_pheno_name_[i + 1] + ".");
        snp_freq.col(i + 1) = snp_freq_buf;
        meta_snp_b_.col(i + 1) = snp_b_buf;
        meta_snp_se_.col(i + 1) = snp_se_buf;
        meta_snp_pval_.col(i + 1) = snp_pval_buf;
        meta_snp_n_o_.col(i + 1) = snp_n_buf;
    }

    // QC of SNPs
    LOGGER.i(0, "Filtering out SNPs with multiple alleles or missing value ...");

    std::vector<std::string> badsnps;
    badsnps = remove_bad_snps(meta_snp_name_, meta_remain_snp_, snp_val_flag_, snp_a1, snp_a2, snp_freq, meta_snp_b_, meta_snp_se_, meta_snp_pval_, meta_snp_n_o_,
                              snp_name_map_, allele1_, allele2_, 1, ncovar, out_);

    if (badsnps.size() > 0) {
        mr::update_id_map_rm(badsnps, snp_name_map_, include_);
        update_mtcojo_snp_rm(badsnps, meta_snp_name_map_, meta_remain_snp_);
    }

    // For output
    meta_snp_a1_ = snp_a1[0];
    meta_snp_a2_ = snp_a2[0];
    meta_snp_freq_ = snp_freq;
    nsnp = meta_remain_snp_.size();
    if (nsnp < 1) LOGGER.e(0, "no SNP is retained after filtering.");
    else LOGGER.i(0, std::to_string(nsnp) + " SNPs are retained after filtering.");

    // Only keep SNPs with p-value < threshold
    double pval_thresh = gwas_thresh;
    std::vector<std::string> keptsnps;

    keptsnps = filter_meta_snp_pval(meta_snp_name_, meta_remain_snp_, meta_snp_pval_, 1, 1 + ncovar, snp_val_flag_, pval_thresh);
    mr::update_id_map_kp(keptsnps, snp_name_map_, include_);
    std::stringstream ss;
    ss << std::scientific << std::setprecision(1) << gwas_thresh;
    LOGGER.i(0, "There are " + std::to_string(include_.size()) + " genome-wide significant SNPs with p < " + ss.str() + ".\n");
    const int num_kept_snps = static_cast<int>(keptsnps.size());
    if (num_kept_snps < nsnp_gsmr) LOGGER.w(0, "We will use LD score regression to estimate bxy, because there are not enough significant SNPs for GSMR analysis. At least " + std::to_string(nsnp_gsmr) + " SNPs are required.\n");

    return (include_.size());
}

EigenVector read_external_bxy(std::string filestr, std::vector<std::string> covar_pheno_name) {
    // Read the external bxy
    int i = 0, ncovar = covar_pheno_name.size();
    std::string strbuf = "";
    EigenVector bxy_est(ncovar);
    std::map<std::string, int> covar_pheno_map;
    bxy_est.setConstant(-999999.0);

    std::ifstream extern_bxy(filestr.c_str());
    if (!extern_bxy) LOGGER.e(0, "cannot open the file [" + filestr + "] to read.");

    for (i = 0; i < ncovar; i++) covar_pheno_map.insert(std::pair<std::string, int>(covar_pheno_name[i], i));

    while (std::getline(extern_bxy, strbuf)) {
        std::istringstream linebuf(strbuf);
        std::istream_iterator<std::string> begin(linebuf), end;
        std::vector<std::string> line_elements(begin, end);
        if (line_elements.size() != 2) LOGGER.e(0, "the format of file [" + filestr + "] is not correct.");
        std::string phenotype_name = line_elements[0].c_str();
        auto iter = covar_pheno_map.find(phenotype_name);
        if (iter == covar_pheno_map.end()) continue;
        bxy_est(iter->second) = atof(line_elements[1].c_str());
    }

    return (bxy_est);
}

std::vector<std::string> MRAnalysis::clumping_meta(EigenVector snp_chival, std::vector<bool> snp_flag, double pval_thresh, int wind_size, double r2_thresh) {
    wind_size = wind_size * 1e3;
    // Only select SNPs that are matched with plink binary file
    std::vector<std::pair<double, int>> snp_pvalbuf;
    int i = 0, indx = 0, nsnp_plink = include_.size(), nsnp_meta = meta_remain_snp_.size();
    double pval_value = 0.0;
    std::string snpbuf = "", snpbuf_left = "", snpbuf_right = "";
    std::map<std::string, int>::iterator iter;

    // Sort the p-value
    for (i = 0; i < nsnp_meta; i++) {
        if (!snp_flag[i]) continue;
        iter = snp_name_map_.find(meta_snp_name_[meta_remain_snp_[i]]);
        if (iter == snp_name_map_.end()) continue;
        snp_pvalbuf.emplace_back(snp_chival(meta_remain_snp_[i]), meta_remain_snp_[i]);
    }

    std::stable_sort(snp_pvalbuf.begin(), snp_pvalbuf.end());
    std::reverse(snp_pvalbuf.begin(), snp_pvalbuf.end());

    int nsnp_clumped = snp_pvalbuf.size();
    pval_thresh = distributions::chi_square_quantile(pval_thresh, 1);
    // Start to clump
    std::map<std::string, bool> clumped_snp;
    for (i = 0; i < nsnp_clumped; i++) {
        pval_value = snp_pvalbuf[i].first;
        if (pval_value <= pval_thresh) continue;
        indx = snp_pvalbuf[i].second;
        clumped_snp.insert(std::pair<std::string, bool>(meta_snp_name_[indx], false));
    }

    std::map<std::string, bool>::iterator iter_clump;
    int geno_indx = 0, geno_indx_j = 0, geno_indx_buf = 0, geno_indx_center = 0, nindi = keep_.size();
    int left_indx = 0, right_indx = 0;
    double r2_left = 0.0, r2_right = 0.0;
    std::vector<std::string> indices_snp;
    EigenVector snp_genotypes(nindi), x_j(nindi);
    nsnp_clumped = clumped_snp.size();
    for (i = 0; i < nsnp_clumped; i++) {
        indx = snp_pvalbuf[i].second;
        snpbuf = meta_snp_name_[indx];
        if (clumped_snp[snpbuf]) continue;
        iter = snp_name_map_.find(snpbuf);
        geno_indx = iter->second;
        geno_indx_center = std::find(include_.begin(), include_.end(), geno_indx) - include_.begin();
        makex_eigen_vector(geno_indx_center, snp_genotypes, false, true);
        geno_indx_j = geno_indx_center;
        // Left side
        while (1) {
            r2_left = -1;
            geno_indx_j--;
            if (geno_indx_j < 0) break;
            snpbuf_left = snp_name_[include_[geno_indx_j]];
            if (chr_[geno_indx] == chr_[include_[geno_indx_j]] && abs(bp_[geno_indx] - bp_[include_[geno_indx_j]]) < wind_size) {
                iter_clump = clumped_snp.find(snpbuf_left);
                if (iter_clump == clumped_snp.end()) continue;
                // r2
                makex_eigen_vector(geno_indx_j, x_j, false, true);
                r2_left = snp_genotypes.dot(x_j) / sqrt(snp_genotypes.dot(snp_genotypes) * x_j.dot(x_j));
                r2_left = r2_left * r2_left;
                // save the SNP
                if (r2_left >= r2_thresh) iter_clump->second = true;
            } else {
                break;
            }
        }
        // Right side
        geno_indx_j = geno_indx_center;
        while (1) {
            r2_right = -1;
            geno_indx_j++;
            if (geno_indx_j >= nsnp_plink) break;
            snpbuf_right = snp_name_[include_[geno_indx_j]];
            if (chr_[geno_indx] == chr_[include_[geno_indx_j]] && abs(bp_[geno_indx] - bp_[include_[geno_indx_j]]) < wind_size) {
                iter_clump = clumped_snp.find(snpbuf_right);
                if (iter_clump == clumped_snp.end()) continue;
                // r2
                makex_eigen_vector(geno_indx_j, x_j, false, true);
                r2_right = snp_genotypes.dot(x_j) / sqrt(snp_genotypes.dot(snp_genotypes) * x_j.dot(x_j));
                r2_right = r2_right * r2_right;
                // Save the SNP
                if (r2_right >= r2_thresh) iter_clump->second = true;
            } else {
                break;
            }
        }
        indices_snp.push_back(snpbuf);
    }

    return indices_snp;
}

std::vector<int> rm_cor_elements(EigenMatrix r_mat, double r2_thresh, bool r2_flag) {
    int i = 0, j = 0, num_ld_snp = r_mat.cols();
    std::vector<int> kept_id;

    if (r2_flag) r2_thresh = sqrt(r2_thresh);
    // identify the positions where you see a value > than the threshold
    std::vector<int> rm_mat_id1, rm_mat_id2;
    for (i = 0; i < num_ld_snp; i++) {
        for (j = 0; j < i; j++) {
            if (std::abs(r_mat(i, j)) > r2_thresh) {
                rm_mat_id1.push_back(i);
                rm_mat_id2.push_back(j);
            }
        }
    }

    if (rm_mat_id1.size() > 0) {
        int scratch_value = 0;
        // count the number of appearance of each "position" in the vector, which involves a few steps
        std::vector<int> rm_uni_id(rm_mat_id1);
        rm_uni_id.insert(rm_uni_id.end(), rm_mat_id2.begin(), rm_mat_id2.end());
        std::stable_sort(rm_uni_id.begin(), rm_uni_id.end());
        rm_uni_id.erase(std::unique(rm_uni_id.begin(), rm_uni_id.end()), rm_uni_id.end());
        std::map<int, int> rm_uni_id_count;
        const int num_unique_ids = static_cast<int>(rm_uni_id.size());
        for (i = 0; i < num_unique_ids; i++) {
            scratch_value = std::count(rm_mat_id1.begin(), rm_mat_id1.end(), rm_uni_id[i]) + std::count(rm_mat_id2.begin(), rm_mat_id2.end(), rm_uni_id[i]);
            rm_uni_id_count.insert(std::pair<int, int>(rm_uni_id[i], scratch_value));
        }

        // swapping
        std::map<int, int>::iterator iter1, iter2;
        int n_buf = rm_mat_id1.size();
        for (i = 0; i < n_buf; i++) {
            iter1 = rm_uni_id_count.find(rm_mat_id1[i]);
            iter2 = rm_uni_id_count.find(rm_mat_id2[i]);
            if (iter1->second < iter2->second) {
                scratch_value = rm_mat_id1[i];
                rm_mat_id1[i] = rm_mat_id2[i];
                rm_mat_id2[i] = scratch_value;
            }
        }

        std::stable_sort(rm_mat_id1.begin(), rm_mat_id1.end());
        rm_mat_id1.erase(std::unique(rm_mat_id1.begin(), rm_mat_id1.end()), rm_mat_id1.end());

        int k = 0;
        kept_id.resize(num_ld_snp - rm_mat_id1.size());
        for (i = 0, j = 0, k = 0; i < num_ld_snp; i++) {
            if (i == rm_mat_id1[j]) {
                j++;
                continue;
            }
            kept_id[k] = i;
            k++;
        }
    } else {
        kept_id.resize(num_ld_snp);
        for (i = 0; i < num_ld_snp; i++) kept_id[i] = i;
    }

    return kept_id;
}

void adjust_ld_r_fdr(EigenMatrix& ld_r_mat, std::vector<int> kept_id, std::vector<std::pair<double, int>> ld_pval, int num_ld_snp, double thresh) {
    int i = 0, nproc = ld_pval.size(), row_indx = 0, col_indx = 0;
    std::vector<double> pval_buf(nproc);

    for (i = 0; i < nproc; i++) pval_buf[i] = ld_pval[i].first;

    pval_buf = distributions::benjamini_hochberg(pval_buf);

    for (i = 0; i < nproc; i++) {
        if (pval_buf[i] < thresh) break;
        row_indx = ld_pval[i].second / num_ld_snp;
        col_indx = ld_pval[i].second % num_ld_snp;
        ld_r_mat(kept_id[row_indx], kept_id[col_indx]) = ld_r_mat(kept_id[col_indx], kept_id[row_indx]) = 0;
    }
}

std::vector<int> init_interval_bxy(EigenVector bxy_sort, EigenVector bxy, std::vector<int> kept_id, double lower_prob, double upper_prob) {
    int i = 0, nsnp = kept_id.size();
    std::vector<int> ci_index;

    double lower_bounder = stat_lib::quantile(bxy_sort, lower_prob);
    double upper_bounder = stat_lib::quantile(bxy_sort, upper_prob);
    for (i = 0; i < nsnp; i++) {
        if (bxy(kept_id[i]) >= lower_bounder && bxy(kept_id[i]) <= upper_bounder)
            ci_index.push_back(kept_id[i]);
    }

    return (ci_index);
}

int topsnp_bxy(EigenVector bxy, EigenVector bzx, EigenVector bzx_se, std::map<std::string, int> meta_snp_name_map, std::vector<std::string> indices_snp, std::vector<int> kept_id, int n_indices_snp) {
    // find the top SNP
    int i = 0, topindex = -9;
    double lower_bounder = 0.0, upper_bounder = 0.0, max_bzx_chival = 0.0;
    EigenVector bxy_sort(n_indices_snp);
    std::map<std::string, int>::iterator iter;
    for (i = 0; i < n_indices_snp; i++) bxy_sort(i) = bxy(kept_id[i]);
    std::stable_sort(bxy_sort.data(), bxy_sort.data() + bxy_sort.size());
    lower_bounder = stat_lib::quantile(bxy_sort, 0.4);
    upper_bounder = stat_lib::quantile(bxy_sort, 0.6);
    for (i = 0; i < n_indices_snp; i++) {
        if (bxy(kept_id[i]) >= lower_bounder && bxy(kept_id[i]) <= upper_bounder) {
            iter = meta_snp_name_map.find(indices_snp[kept_id[i]]);
            int snp_index = iter->second;
            double chisq_value = bzx(snp_index) * bzx(snp_index) / (bzx_se(snp_index) * bzx_se(snp_index));
            if (chisq_value > max_bzx_chival) {
                max_bzx_chival = chisq_value;
                topindex = kept_id[i];
            }
        }
    }
    return (topindex);
}

void est_cov_bxy(EigenMatrix& cov_bxy_p1, EigenMatrix& cov_bxy_p2, EigenVector bzx, EigenVector bzx_se, EigenVector bzy_se, EigenMatrix ld_r_mat,
                 std::map<std::string, int> meta_snp_name_map, std::vector<std::string> indices_snp, std::vector<int> kept_id) {

    int n_indices_snp = kept_id.size();
    EigenVector zscore_inv1(n_indices_snp), zscore_inv2(n_indices_snp);

    #pragma omp parallel for
    for (int i = 0; i < n_indices_snp; i++) {
        std::map<std::string, int>::iterator iter;
        iter = meta_snp_name_map.find(indices_snp[kept_id[i]]);
        zscore_inv1(i) = bzx_se(iter->second) / bzx(iter->second);
        zscore_inv2(i) = bzy_se(iter->second) / bzx(iter->second);
    }

    #pragma omp parallel for
    for (int i = 0; i < n_indices_snp; i++) {
        for (int j = i; j < n_indices_snp; j++) {
            cov_bxy_p1(i, j) = cov_bxy_p1(j, i) = ld_r_mat(kept_id[i], kept_id[j]) * zscore_inv2(i) * zscore_inv2(j);
            cov_bxy_p2(i, j) = cov_bxy_p2(j, i) = ld_r_mat(kept_id[i], kept_id[j]) * zscore_inv1(i) * zscore_inv1(j);
        }
    }
}

void est_cov_bxy_gsmr(EigenMatrix& cov_bxy, double bxy_hat, EigenVector bzx, EigenVector bzx_se, EigenVector bzy_se, EigenMatrix ld_r_mat,
                      std::map<std::string, int> meta_snp_name_map, std::vector<std::string> indices_snp, std::vector<int> kept_id) {
    int n_indices_snp = kept_id.size();
    EigenMatrix cov_bxy_p1(n_indices_snp, n_indices_snp), cov_bxy_p2(n_indices_snp, n_indices_snp);
    est_cov_bxy(cov_bxy_p1, cov_bxy_p2, bzx, bzx_se, bzy_se, ld_r_mat,
                meta_snp_name_map, indices_snp, kept_id);
    cov_bxy = cov_bxy_p1 + cov_bxy_p2 * (bxy_hat * bxy_hat);
}

std::vector<double> est_bxy_gsmr(EigenVector bxy_sort, EigenVector bxy, std::vector<std::string> indices_snp, std::vector<int> kept_id, EigenVector bzx, EigenVector bzx_se, EigenVector bzy, EigenVector bzy_se, EigenMatrix ld_r_mat, std::map<std::string, int> meta_snp_name_map, EigenVector& vec_1t_v) {
    double bxy_median = stat_lib::quantile(bxy_sort, 0.50);

    // cov(bxy_i, bxy_j)
    int i = 0, n_indices_snp = kept_id.size();
    EigenMatrix cov_bxy(n_indices_snp, n_indices_snp);
    est_cov_bxy_gsmr(cov_bxy, bxy_median, bzx, bzx_se, bzy_se, ld_r_mat,
                     meta_snp_name_map, indices_snp, kept_id);

    EigenVector bxy_kept(n_indices_snp);
    for (i = 0; i < n_indices_snp; i++) bxy_kept(i) = bxy(kept_id[i]);

    // gsmr
    Eigen::VectorXd vec_1 = Eigen::VectorXd::Ones(n_indices_snp);
    cov_bxy = cov_bxy + EPS * EigenMatrix::Identity(n_indices_snp, n_indices_snp);
    Eigen::LDLT<EigenMatrix> ldlt_cov_bxy(cov_bxy);

    if (ldlt_cov_bxy.vectorD().minCoeff() <= 0)
        LOGGER.e(0, "the variance-covariance matrix of bxy is not invertible.");
    EigenMatrix cov_bxy_inv = EigenMatrix::Identity(n_indices_snp, n_indices_snp);
    ldlt_cov_bxy.solveInPlace(cov_bxy_inv);
    vec_1t_v = vec_1.transpose() * cov_bxy_inv;
    double mat_buf = vec_1t_v.dot(vec_1);
    double bxy_gsmr_se = 1 / mat_buf;
    mat_buf = vec_1t_v.dot(bxy_kept);
    double bxy_gsmr = bxy_gsmr_se * mat_buf;
    double bxy_gsmr_pval = distributions::chi_square_upper_sentinel(bxy_gsmr * bxy_gsmr / bxy_gsmr_se, 1);
    bxy_gsmr_se = sqrt(bxy_gsmr_se);
    // save the result
    std::vector<double> rst(4);
    rst[0] = bxy_gsmr;
    rst[1] = bxy_gsmr_se;
    rst[2] = bxy_gsmr_pval;
    rst[3] = (double)n_indices_snp;
    return rst;
}

void est_diff_bxy(EigenVector& bxy_diff, double bxy_est, std::vector<std::string> indices_snp, std::vector<int> kept_id,
                  EigenVector bzx, EigenVector bzy, std::map<std::string, int> meta_snp_name_map) {
    int n_indices_snp = kept_id.size();

    #pragma omp parallel for
    for (int i = 0; i < n_indices_snp; i++) {
        auto iter = meta_snp_name_map.find(indices_snp[kept_id[i]]);
        double difference_value = bzy(iter->second) / bzx(iter->second) - bxy_est;
        bxy_diff(i) = difference_value;
    }
}

int topsnp_heidi_outlier(EigenVector bxy, std::vector<int> kept_id, std::vector<int> ci_index, EigenVector bzx, EigenVector bzx_se, std::vector<std::string> indices_snp, std::map<std::string, int> meta_snp_name_map) {
    int nbins = 5, n_candidate_snp = ci_index.size();
    // 1. 5 bins of bxy
    double hist_prob[6] = {0, 0.2, 0.4, 0.6, 0.8, 1.0};
    double lower_bounder[5], upper_bounder[5];

    EigenVector bxy_sort(n_candidate_snp);
    for (int i = 0; i < n_candidate_snp; i++) bxy_sort(i) = bxy(kept_id[ci_index[i]]);
    std::stable_sort(bxy_sort.data(), bxy_sort.data() + n_candidate_snp);

    for (int i = 0; i < nbins; i++) {
        lower_bounder[i] = stat_lib::quantile(bxy_sort, hist_prob[i]);
        upper_bounder[i] = stat_lib::quantile(bxy_sort, hist_prob[i + 1]);
    }

    // 2. calculate mean(chi^2) in each bin
    int topsnp_bin[5];
    double chisq_bin[5], maximum_chisq[5], nsnps_bin[5];
    for (int i = 0; i < nbins; i++) {
        topsnp_bin[i] = 0;
        chisq_bin[i] = maximum_chisq[i] = nsnps_bin[i] = 0.0;
    }
    for (int i = 0; i < n_candidate_snp; i++) {
        for (int j = 0; j < nbins; j++) {
            if (bxy(kept_id[ci_index[i]]) < lower_bounder[j] || bxy(kept_id[ci_index[i]]) >= upper_bounder[j]) continue;
            auto iter = meta_snp_name_map.find(indices_snp[kept_id[ci_index[i]]]);
            double chisq_value = (bzx(iter->second) * bzx(iter->second)) / (bzx_se(iter->second) * bzx_se(iter->second));
            chisq_bin[j] += chisq_value;
            nsnps_bin[j]++;
            if (maximum_chisq[j] < chisq_value) {
                maximum_chisq[j] = chisq_value;
                topsnp_bin[j] = ci_index[i];
            }
            break;
        }
    }

    // 3. select the top SNP
    int topsnp_index = 0;
    double max_chisq_bin = 0.0;
    for (int i = 0; i < nbins; i++) {
        if (nsnps_bin[i] < 1.0) continue;
        chisq_bin[i] /= nsnps_bin[i];
        if (max_chisq_bin < chisq_bin[i]) {
            max_chisq_bin = chisq_bin[i];
            topsnp_index = topsnp_bin[i];
        }
    }

    return (topsnp_index);
}

double heidi_outlier_topsnp(EigenVector& indi_het_pval, EigenVector bxy, EigenMatrix cov_bxy, std::vector<int> kept_id, EigenVector bzx, EigenVector bzy, int topsnp_index, std::vector<std::string> indices_snp, std::map<std::string, int> meta_snp_name_map, bool multi_snp_heidi_flag) {
    int n_indices_snp = kept_id.size();

    // 1. bxy_difference = bxy_i - bxy_top
    EigenVector bxy_difference(n_indices_snp);
    est_diff_bxy(bxy_difference, bxy(kept_id[topsnp_index]), indices_snp, kept_id, bzx, bzy, meta_snp_name_map);

    // 2. var(bxy_difference)
    EigenMatrix var_d = cov_bxy + cov_bxy(topsnp_index, topsnp_index) * EigenMatrix::Ones(n_indices_snp, n_indices_snp);
    for (int i = 0; i < n_indices_snp; i++) var_d.col(i) -= cov_bxy.col(topsnp_index);
    for (int i = 0; i < n_indices_snp; i++) var_d.row(i) -= cov_bxy.col(topsnp_index);
    var_d(topsnp_index, topsnp_index) = 1;

    // 3. bxy_difference^2/var(bxy_difference)
    indi_het_pval.resize(n_indices_snp);
    for (int i = 0; i < n_indices_snp; i++) {
        indi_het_pval[i] = distributions::chi_square_upper_sentinel(bxy_difference(i) * bxy_difference(i) / var_d(i, i), 1);
    }
    if (!multi_snp_heidi_flag) {
        // single-SNP HEIDI-outlier
        return 0.0;
    } else {
        // multi-SNP HEIDI-outlier
        // exclude the top SNP
        remove_element(bxy_difference, topsnp_index);
        remove_row(var_d, topsnp_index);
        remove_column(var_d, topsnp_index);
        // Saddle point method
        EigenMatrix corr_d(n_indices_snp - 1, n_indices_snp - 1);
        corr_d.setIdentity(n_indices_snp - 1, n_indices_snp - 1);
        #pragma omp parallel for
        for (int i = 0; i < (n_indices_snp - 2); i++)
            for (int j = i + 1; j < (n_indices_snp - 1); j++)
                corr_d(i, j) = corr_d(j, i) = var_d(i, j) / sqrt(var_d(i, i) * var_d(j, j));
        double chival = (bxy_difference.array() * bxy_difference.array() / var_d.diagonal().array()).sum();
        Eigen::SelfAdjointEigenSolver<EigenMatrix> saes(corr_d);
        double global_heidi_pval = distributions::weighted_chi_square_upper(chival, saes.eigenvalues().cast<double>());
        return (global_heidi_pval);
    }
}

std::vector<int> keep_non_associate_snp(EigenVector bzy_pval, std::vector<std::string> indices_snp, std::vector<int> kept_id, std::map<std::string, int> meta_snp_name_map, double pval_thresh) {
    int n_indices_snp = kept_id.size();
    std::vector<int> ci_index;

    for (int i = 0; i < n_indices_snp; i++) {
        auto iter = meta_snp_name_map.find(indices_snp[kept_id[i]]);
        if (bzy_pval(iter->second) < pval_thresh) continue;
        ci_index.push_back(i);
    }

    return (ci_index);
}

int indi_heidi_outlier_topsnp_iter(EigenVector bxy, EigenMatrix& cov_bxy, EigenVector bzx, EigenVector bzx_se, EigenVector bzy, EigenVector bzy_se, EigenVector bzy_pval,
                                   EigenMatrix ld_r_mat, std::map<std::string, int> meta_snp_name_map, std::vector<std::string> indices_snp, std::vector<int>& kept_id, double heidi_thresh) {
    int n_indices_snp = kept_id.size();
    double pval_thresh = 5e-8;
    std::vector<int> ci_index;
    // 1. removing SNPs with significant bzy
    ci_index.resize(n_indices_snp);
    for (int i = 0; i < n_indices_snp; i++) ci_index[i] = i;

    // 2. removing SNPs with extreme bxy, [0.05, 0.95]
    int n_candidate_snp = ci_index.size();
    EigenVector bxy_sort(n_candidate_snp), bxy_tmp(n_indices_snp);
    for (int i = 0; i < n_candidate_snp; i++) bxy_sort(i) = bxy(kept_id[ci_index[i]]);
    for (int i = 0; i < n_indices_snp; i++) bxy_tmp(i) = bxy(kept_id[i]);
    std::stable_sort(bxy_sort.data(), bxy_sort.data() + n_candidate_snp);
    ci_index = init_interval_bxy(bxy_sort, bxy_tmp, ci_index, 0.05, 0.95);
    if (ci_index.size() == 0) {
        kept_id.clear();
        return 0;
    }

    // 3. choose the top SNP
    int topsnp_index = topsnp_heidi_outlier(bxy, kept_id, ci_index, bzx, bzx_se, indices_snp, meta_snp_name_map);

    // 4. single-SNP HEIDI-outlier analysis
    EigenVector indi_het_pval(n_indices_snp);
    heidi_outlier_topsnp(indi_het_pval, bxy, cov_bxy, kept_id, bzx, bzy, topsnp_index, indices_snp, meta_snp_name_map, false);

    // 5. remove the SNP with the smallest HEIDI p-value
    std::ptrdiff_t filtered_snp_index = 0;
    double minimum_pvalue = 1.0;
    minimum_pvalue = indi_het_pval.minCoeff(&filtered_snp_index);

    if (minimum_pvalue < heidi_thresh) {
        kept_id.erase(kept_id.begin() + filtered_snp_index);
        remove_row(cov_bxy, filtered_snp_index);
        remove_column(cov_bxy, filtered_snp_index);
    }

    return 1;
}

double global_heidi_outlier_topsnp_iter(EigenVector bxy, EigenMatrix& cov_bxy, EigenVector bzx, EigenVector bzx_se, EigenVector bzy, EigenVector bzy_se, EigenVector bzy_pval,
                                        EigenMatrix ld_r_mat, std::map<std::string, int> meta_snp_name_map, std::vector<std::string> indices_snp, std::vector<int>& kept_id, double heidi_thresh) {
    int n_indices_snp = kept_id.size();
    double pval_thresh = 5e-8;
    std::vector<int> ci_index;
    // 1. removing SNPs with significant bzy
    ci_index = keep_non_associate_snp(bzy_pval, indices_snp, kept_id, meta_snp_name_map, pval_thresh);
    LOGGER.i(0, std::to_string(ci_index.size()) + " of " + std::to_string(n_indices_snp) +
                    " SNPs remain eligible for focal-SNP selection after excluding SNPs associated with the outcome at p < 5e-8.");

    // 2. removing SNPs with extreme bxy, [0.05, 0.95]
    int n_candidate_snp = ci_index.size();
    EigenVector bxy_sort(n_candidate_snp), bxy_tmp(n_indices_snp);
    for (int i = 0; i < n_candidate_snp; i++) bxy_sort(i) = bxy(kept_id[ci_index[i]]);
    for (int i = 0; i < n_indices_snp; i++) bxy_tmp(i) = bxy(kept_id[i]);
    std::stable_sort(bxy_sort.data(), bxy_sort.data() + n_candidate_snp);
    ci_index = init_interval_bxy(bxy_sort, bxy_tmp, ci_index, 0.05, 0.95);
    LOGGER.i(0, std::to_string(ci_index.size()) + " of " + std::to_string(n_candidate_snp) +
                    " focal-SNP candidates remain after restricting bxy to the 5th-95th percentile interval.");

    if (ci_index.size() == 0) {
        kept_id.clear();
        return (-9);
    }

    // 3. choose the top SNP
    int topsnp_index = topsnp_heidi_outlier(bxy, kept_id, ci_index, bzx, bzx_se, indices_snp, meta_snp_name_map);

    // 4. single-SNP and multi-SNPs HEIDI-outlier analyses
    double global_heidi_pvalue = 1.0;
    EigenVector indi_het_pval(n_indices_snp);
    global_heidi_pvalue = heidi_outlier_topsnp(indi_het_pval, bxy, cov_bxy, kept_id, bzx, bzy, topsnp_index, indices_snp, meta_snp_name_map, true);

    // 5. return the index of the SNP with the smallest HEIDI p-value, if global_heidi_pval < threshold
    if (global_heidi_pvalue < heidi_thresh) {
        std::ptrdiff_t filtered_snp_index = 0;
        double minimum_pvalue = 1.0;
        minimum_pvalue = indi_het_pval.minCoeff(&filtered_snp_index);
        kept_id.erase(kept_id.begin() + filtered_snp_index);
        remove_row(cov_bxy, filtered_snp_index);
        remove_column(cov_bxy, filtered_snp_index);
    }

    return (global_heidi_pvalue);
}

std::vector<double> MRAnalysis::gsmr_meta(std::vector<std::string>& snp_instru, EigenVector bzx, EigenVector bzx_se, EigenVector bzx_pval, EigenVector bzy, EigenVector bzy_se, EigenVector bzy_pval, double rho_pheno, std::vector<bool> snp_flag, double gwas_thresh, int wind_size, double r2_thresh, double std_heidi_thresh, double global_heidi_thresh, double ld_fdr_thresh, int nsnp_gsmr, std::string& pleio_snps, std::string& err_msg) {

    int i = 0, j = 0, nsnp = include_.size(), nindi = keep_.size();
    std::vector<std::string> indices_snp;
    std::vector<double> rst(n_gsmr_rst_item_);
    for (i = 0; i < n_gsmr_rst_item_; i++) rst[i] = nan("");

    if (nsnp < nsnp_gsmr) {
        err_msg = "Not enough SNPs to perform the GSMR analysis. At least " + std::to_string(nsnp_gsmr) + " SNPs are required.";
        return rst;
    }

    // clumping analysis
    EigenVector bzx_chival = bzx.array() * bzx.array() / (bzx_se.array() * bzx_se.array());
    indices_snp = clumping_meta(bzx_chival, snp_flag, gwas_thresh, wind_size, r2_thresh);
    int n_indices_snp = indices_snp.size();

    std::stringstream ss1, ss2;
    ss1 << std::scientific << std::setprecision(1) << gwas_thresh;
    ss2 << std::fixed << std::setprecision(2) << r2_thresh;
    if (n_indices_snp < nsnp_gsmr) {
        LOGGER.i(0, std::to_string(n_indices_snp) + " index SNPs are obtained from the clumping analysis with p < " + ss1.str() + " and LD r2 < " + ss2.str() + ".");
        err_msg = "Not enough SNPs to perform the GSMR analysis. At least " + std::to_string(nsnp_gsmr) + " SNPs are required.";
        return rst;
    }

    // LD r
    Eigen::MatrixXf x_sub(nindi, n_indices_snp);
    std::vector<int> snp_sn(n_indices_snp);
    std::map<std::string, int>::iterator iter;
    int snp_index = 0;
    for (i = 0; i < n_indices_snp; i++) {
        iter = snp_name_map_.find(indices_snp[i]);
        snp_index = iter->second;
        snp_sn[i] = std::find(include_.begin(), include_.end(), snp_index) - include_.begin();
    }

    // construct design_matrix coefficient
    EigenMatrix ld_r_mat(n_indices_snp, n_indices_snp);
    make_x_mat_subset(x_sub, snp_sn, true);

    double x_sd1 = 0.0, x_sd2 = 0.0, x_cov = 0.0;
    ld_r_mat = Eigen::MatrixXd::Identity(n_indices_snp, n_indices_snp);
    for (i = 0; i < (n_indices_snp - 1); i++) {
        x_sd1 = x_sub.col(i).norm();
        for (j = (i + 1); j < n_indices_snp; j++) {
            x_cov = x_sub.col(i).dot(x_sub.col(j));
            x_sd2 = x_sub.col(j).norm();
            ld_r_mat(i, j) = ld_r_mat(j, i) = x_cov / (x_sd1 * x_sd2);
        }
    }

    // LD pruning
    std::vector<int> kept_id;
    kept_id = rm_cor_elements(ld_r_mat, r2_thresh, true);
    n_indices_snp = kept_id.size();

    LOGGER.i(0, std::to_string(n_indices_snp) + " index SNPs are obtained from the clumping analysis with p < " + ss1.str() + " and LD r2 < " + ss2.str() + ".");

    if (n_indices_snp < nsnp_gsmr) {
        err_msg = "Not enough SNPs to perform the GSMR analysis. At least " + std::to_string(nsnp_gsmr) + " SNPs are required.";
        return rst;
    }

    // Adjust LD
    int k = 0;
    EigenMatrix ld_pval_mat(n_indices_snp, n_indices_snp);
    std::vector<std::pair<double, int>> ld_pval(n_indices_snp * (n_indices_snp - 1) / 2);

    for (i = 0, k = 0; i < (n_indices_snp - 1); i++) {
        for (j = (i + 1); j < n_indices_snp; j++) {
            ld_pval[k++] = std::make_pair(distributions::chi_square_upper(1, ld_r_mat(kept_id[i], kept_id[j]) * ld_r_mat(kept_id[i], kept_id[j]) * (double)nindi), i * n_indices_snp + j);
        }
    }

    std::stable_sort(ld_pval.begin(), ld_pval.end(), [](const std::pair<double, int> left, const std::pair<double, int> right) { return left.first > right.first; });
    adjust_ld_r_fdr(ld_r_mat, kept_id, ld_pval, n_indices_snp, ld_fdr_thresh);

    // estimate bxy
    EigenVector bxy(indices_snp.size());
    bxy.setZero();
    for (i = 0; i < n_indices_snp; i++) {
        iter = meta_snp_name_map_.find(indices_snp[kept_id[i]]);
        bxy(kept_id[i]) = bzy(iter->second) / bzx(iter->second);
    }

    std::vector<int> remain_index(kept_id);
    bool heidi_flag = stat_lib::nearly_not_equal(std::abs(global_heidi_thresh) + std::abs(std_heidi_thresh), 0) ? true : false;
    if (heidi_flag && n_indices_snp < 10) {
        LOGGER.w(0, "We suggest that users extract this exposure-outcome pair and rerun it as a separate job with HEIDI turned off for comparison.");
    }
    if (heidi_flag && n_indices_snp <= 5) {
        LOGGER.w(0, "Only " + std::to_string(n_indices_snp) + " IVs clumped and HEIDI is not able to run.");
        heidi_flag = false;
    }

    // estimate cov(bxy) matrix for HEIDI-outlier
    EigenMatrix cov_bxy_p1(n_indices_snp, n_indices_snp), cov_bxy_p2(n_indices_snp, n_indices_snp);
    est_cov_bxy(cov_bxy_p1, cov_bxy_p2, bzx, bzx_se, bzy_se, ld_r_mat, meta_snp_name_map_, indices_snp, kept_id);
    EigenVector bxy_kept(n_indices_snp);
    EigenMatrix cov_bxy(n_indices_snp, n_indices_snp);
    EigenMatrix cov_bxy_buf(cov_bxy_p2);
    for (i = 0; i < n_indices_snp; i++) bxy_kept(i) = bxy(kept_id[i]);
    for (i = 0; i < n_indices_snp; i++) {
        cov_bxy_p2.col(i) = cov_bxy_buf.col(i).array() * (bxy_kept * bxy_kept(i)).array();
    }
    cov_bxy = cov_bxy_p1 + cov_bxy_p2;

    if (gsmr_beta_version_ & heidi_flag) {
        // HEIDI-outlier step 1
        int n_kept_snp = 0;
        while (1) {
            n_kept_snp = kept_id.size();
            int process = indi_heidi_outlier_topsnp_iter(bxy, cov_bxy, bzx, bzx_se, bzy, bzy_se, bzy_pval,
                                                         ld_r_mat, meta_snp_name_map_, indices_snp, kept_id, std_heidi_thresh);
            n_indices_snp = kept_id.size();
            if (n_kept_snp - n_indices_snp == 0) break;
            // check
            if (n_indices_snp < nsnp_gsmr || process == 0) {
                err_msg = "Not enough SNPs to perform GSMR analysis. At least " + std::to_string(nsnp_gsmr) + " SNPs are required.";
                return rst;
            }
        }

        // HEIDI-outlier step 2
        double global_heidi_pval = 0.0;
        while (1) {
            // bxy by GSMR
            n_kept_snp = kept_id.size();
            global_heidi_pval = global_heidi_outlier_topsnp_iter(bxy, cov_bxy, bzx, bzx_se, bzy, bzy_se, bzy_pval,
                                                                 ld_r_mat, meta_snp_name_map_, indices_snp, kept_id, global_heidi_thresh);
            n_indices_snp = kept_id.size();
            if (n_kept_snp - n_indices_snp == 0) break;
            // check
            if (n_indices_snp < nsnp_gsmr || global_heidi_pval < 0) {
                err_msg = "Not enough SNPs to perform GSMR analysis. At least " + std::to_string(nsnp_gsmr) + " SNPs are required.";
                return rst;
            }
        }
        rst[4] = global_heidi_pval;
    } else if (!gsmr_beta_version_ & heidi_flag) {
        // HEIDI-outlier using top SNP
        // Step 1, find the top SNP
        int topsnp_index = -9;
        topsnp_index = topsnp_bxy(bxy, bzx, bzx_se, meta_snp_name_map_, indices_snp, kept_id, n_indices_snp);
        if (topsnp_index < 0) {
            err_msg = "Not enough SNPs to perform the GSMR analysis. At least " + std::to_string(nsnp_gsmr) + " SNPs are required.";
            return rst;
        }

        // Step 2, estimate HEIDI-outlier p-value
        // bxy_difference = bxy_i - bxy_gsmr
        EigenVector indi_het_pval(n_indices_snp);
        heidi_outlier_topsnp(indi_het_pval, bxy, cov_bxy, kept_id, bzx, bzy, topsnp_index, indices_snp, meta_snp_name_map_, false);
        std::vector<int> kept_id_tmp;
        for (i = 0; i < n_indices_snp; i++) {
            if (i == topsnp_index) {
                kept_id_tmp.push_back(kept_id[i]);
                continue;
            }
            if (indi_het_pval(i) >= std_heidi_thresh) kept_id_tmp.push_back(kept_id[i]);
        }
        kept_id = kept_id_tmp;
        n_indices_snp = kept_id.size();
    }
    // estimate bxy(gsmr)
    bxy_kept.resize(n_indices_snp);
    for (i = 0; i < n_indices_snp; i++) bxy_kept(i) = bxy(kept_id[i]);
    std::stable_sort(bxy_kept.data(), bxy_kept.data() + n_indices_snp);

    EigenVector vec_1t_v;
    std::vector<double> gsmr_rst = est_bxy_gsmr(bxy_kept, bxy, indices_snp, kept_id, bzx, bzx_se, bzy, bzy_se, ld_r_mat, meta_snp_name_map_, vec_1t_v);
    rst[0] = gsmr_rst[0];
    rst[1] = gsmr_rst[1];
    rst[2] = distributions::chi_square_upper_sentinel(rst[0] * rst[0] / (rst[1] * rst[1]), 1);
    rst[3] = n_indices_snp;

    // save pleiotropic SNPs
    int npleio = remain_index.size() - n_indices_snp;
    if (npleio > 0) {
        int nsnp_kept = remain_index.size();
        for (i = 0, j = 0; i < nsnp_kept && j < n_indices_snp; i++) {
            if (remain_index[i] == kept_id[j]) {
                j++;
                continue;
            }
            pleio_snps += indices_snp[remain_index[i]] + ",";
        }
        if (i < nsnp_kept) {
            for (; i < nsnp_kept; i++) pleio_snps += indices_snp[remain_index[i]] + ",";
        }
        pleio_snps = pleio_snps.substr(0, pleio_snps.size() - 1);
        LOGGER.i(0, std::to_string(npleio) + " pleiotropic SNPs are filtered by HEIDI-outlier analysis.");
    }
    // save the SNPs after HEIDI-outlier
    snp_instru.clear();
    snp_instru.resize(n_indices_snp);
    for (i = 0; i < n_indices_snp; i++)
        snp_instru[i] = indices_snp[kept_id[i]];
    LOGGER.i(0, std::to_string(n_indices_snp) + " index SNPs are retained after HEIDI-outlier analysis.");
    return rst;
}

int read_ld_marker(std::string ref_ld_dirt) {
    // Read the number of markers
    int i = 0, chr_value = 0, ttl_mk_num = 0, chr_num = 22;
    std::string filestr = "", strbuf = "";
    for (i = 0; i < chr_num; i++) {
        filestr = ref_ld_dirt + std::to_string(i + 1) + ".l2.M_5_50";
        std::ifstream ref_marker(filestr.c_str());
        if (!ref_marker) LOGGER.e(0, "cannot open the file [" + filestr + "] to read.");
        std::getline(ref_marker, strbuf);
        std::istringstream linebuf(strbuf);
        std::istream_iterator<std::string> begin(linebuf), end;
        std::vector<std::string> line_elements(begin, end);
        if (line_elements.size() != 1) LOGGER.e(0, "the format of file [" + filestr + "] is incorrect.");
        chr_value = atoi(line_elements[0].c_str());
        ttl_mk_num += chr_value;
        ref_marker.close();
    }
    return ttl_mk_num;
}

std::vector<std::string> read_ld_score_txt(std::string filestr, std::map<std::string, int> snplist_map, std::vector<double>& ld_score) {

    int line_number = 0, snp_index = 0, ldsc_index = 0;
    double ld_score_value = 0.0;
    std::string strbuf = "", snpbuf = "";
    std::vector<std::string> ld_score_snps;
    std::map<std::string, int>::iterator snp_iter;

    std::ifstream ldsc_marker(filestr.c_str());
    while (std::getline(ldsc_marker, strbuf)) {
        line_number++;
        std::istringstream linebuf(strbuf);
        std::istream_iterator<std::string> begin(linebuf), end;
        std::vector<std::string> line_elements(begin, end);
        if (line_elements.size() == 4) {
            ldsc_index = 3;
        } else if (line_elements.size() == 6) {
            ldsc_index = 5;
        } else {
            LOGGER.e(0, "the format of file [" + filestr + "] is incorrect, line " + std::to_string(line_number) + ".");
        }
        if (line_number == 1) continue;
        snpbuf = line_elements[1];
        ld_score_value = atof(line_elements[ldsc_index].c_str());
        // save the data
        snp_iter = snplist_map.find(snpbuf);
        if (snp_iter != snplist_map.end()) {
            snp_index = snp_iter->second;
            ld_score[snp_index] = ld_score_value;
            ld_score_snps.push_back(snpbuf);
        }
    }
    ldsc_marker.close();
    return ld_score_snps;
}

std::vector<std::string> read_ld_score_gz(std::string filestr, std::map<std::string, int> snplist_map, std::vector<double>& ld_score) {
    int snp_index = 0, line_number = 0, ldsc_index = 0;
    double ld_score_value = 0.0;
    std::string snpbuf = "";
    std::vector<std::string> ld_score_snps;
    std::map<std::string, int>::iterator snp_iter;

    std::string err_msg = "Failed to read [" + filestr + "]. An error occurs in line ";

    const int max_line_length = 1024;
    char strbuf[max_line_length];
    gzifstream ldsc_marker(filestr.c_str());
    while (1) {
        ldsc_marker.getline(strbuf, max_line_length, '\n');
        if (ldsc_marker.fail() || !ldsc_marker.good()) break;
        line_number++;
        std::istringstream linebuf(strbuf);
        std::istream_iterator<std::string> begin(linebuf), end;
        std::vector<std::string> line_elements(begin, end);
        if (line_elements.size() == 4) {
            ldsc_index = 3;
        } else if (line_elements.size() == 6) {
            ldsc_index = 5;
        } else {
            LOGGER.e(0, "the format of file [" + filestr + "] is not correct, line " + std::to_string(line_number) + ".");
        }
        if (line_number == 1) continue;
        snpbuf = line_elements[1];
        ld_score_value = atof(line_elements[ldsc_index].c_str());

        // save the data
        snp_iter = snplist_map.find(snpbuf);
        if (snp_iter != snplist_map.end()) {
            snp_index = snp_iter->second;
            ld_score[snp_index] = ld_score_value;
            ld_score_snps.push_back(snpbuf);
        }
    }
    ldsc_marker.close();
    return ld_score_snps;
}

std::vector<std::string> read_ld_score(std::string ld_dirt, std::map<std::string, int> snplist_map, int nsnp, std::vector<double>& ld_score) {

    // Read the reference / weighted LD score
    int i = 0, chr_num = 22;
    std::string filestr_t1 = "", filestr_t2 = "";
    std::vector<std::string> ld_score_snps, snpbuf;

    ld_score.clear();
    ld_score.resize(nsnp);
    for (i = 0; i < nsnp; i++) ld_score[i] = -9.0;
    for (i = 0; i < chr_num; i++) {
        filestr_t1 = ld_dirt + std::to_string(i + 1) + ".l2.ldscore";
        filestr_t2 = ld_dirt + std::to_string(i + 1) + ".l2.ldscore.gz";
        if (file_exists(filestr_t1)) {
            snpbuf = read_ld_score_txt(filestr_t1, snplist_map, ld_score);
            ld_score_snps.insert(ld_score_snps.end(), snpbuf.begin(), snpbuf.end());
        } else if (file_exists(filestr_t2)) {
            snpbuf = read_ld_score_gz(filestr_t2, snplist_map, ld_score);
            ld_score_snps.insert(ld_score_snps.end(), snpbuf.begin(), snpbuf.end());
        } else LOGGER.e(0, "cannot open the file [" + filestr_t1 + "] or [" + filestr_t2 + "] to read.");
    }

    return ld_score_snps;
}

EigenVector update_weights_hsq(double intercept, double hsq, int ttl_mk_num, int n_ld_snp, EigenVector ref_ld, EigenVector w_ld, EigenVector sample_size) {
    int i = 0;
    if (hsq < 0.0) hsq = 0.0;
    if (hsq > 1.0) hsq = 1.0;
    for (i = 0; i < n_ld_snp; i++) {
        if (ref_ld(i) < 1.0) ref_ld(i) = 1.0;
        if (w_ld(i) < 1.0) w_ld(i) = 1.0;
    }
    EigenVector intercept_vec = intercept * EigenVector::Ones(n_ld_snp);
    EigenVector denominator = (intercept_vec + hsq / (double)ttl_mk_num * sample_size.cwiseProduct(ref_ld));
    denominator = 2 * w_ld.cwiseProduct(denominator.cwiseProduct(denominator));
    EigenVector numerator = EigenVector::Ones(n_ld_snp);
    numerator = numerator.cwiseQuotient(denominator);
    return numerator;
}

EigenVector compute_irls(double& intercept, double& hsq, EigenMatrix design_matrix, EigenVector response, EigenVector wt, EigenVector ref_ld, EigenVector w_ld, EigenVector sample_size, int ttl_mk_num, int n_ld_snp, bool intercept_flag, bool x_flag) {
    EigenVector weights;
    EigenVector wx(design_matrix.col(0));
    // design_matrix = design_matrix*sqrt(weights); response = response*sqrt(weights);
    wt = wt.cwiseSqrt();
    wt = wt / wt.sum();
    design_matrix.col(0) = design_matrix.col(0).cwiseProduct(wt);
    design_matrix.col(1) = design_matrix.col(1).cwiseProduct(wt);
    response = response.cwiseProduct(wt);
    // coefficients = (design_matrix' design_matrix)^-1 design_matrix' response
    if (intercept_flag) {
        EigenMatrix xt_x;
        EigenVector xt_y, b_coeff;
        xt_x = design_matrix.transpose() * design_matrix;
        xt_y = design_matrix.transpose() * response;
        b_coeff = xt_x.ldlt().solve(xt_y);
        // update h2
        hsq = b_coeff(0) * (double)ttl_mk_num / sample_size.mean();
        intercept = b_coeff(1);
    } else {
        double xt_x = 0.0, xt_y = 0.0, b_coeff = 0.0;
        xt_x = design_matrix.col(0).dot(design_matrix.col(0));
        xt_y = design_matrix.col(0).dot(response);
        b_coeff = xt_y / xt_x;
        // update h2
        hsq = b_coeff * (double)ttl_mk_num / sample_size.mean();
    }

    // weights
    if (x_flag) {
        weights = update_weights_hsq(intercept, hsq, ttl_mk_num, n_ld_snp, wx, w_ld, sample_size);
    } else {
        weights = update_weights_hsq(intercept, hsq, ttl_mk_num, n_ld_snp, ref_ld, w_ld, sample_size);
    }

    return weights;
}

std::vector<double> est_hsq_trait_2_steps(EigenVector chival, EigenVector sample_size, EigenVector ref_ld, EigenVector w_ld, int n_ld_snp, int ttl_mk_num) {
    int i = 0, n_subset_snp = 0;
    double thresh = 30;
    std::vector<int> subset_indx;
    EigenVector subset_chi, subset_n, subset_ref_ld, subset_w_ld;

    // Estimate prior of the weights
    EigenVector denominator = ref_ld.cwiseProduct(sample_size);
    double h_prior = (chival.mean() - 1) * (double)ttl_mk_num / denominator.mean();
    double intercept_prior = 1.0;
    EigenVector wt_ttl = update_weights_hsq(intercept_prior, h_prior, ttl_mk_num, n_ld_snp, ref_ld, w_ld, sample_size);
    EigenVector subset_wt;
    EigenMatrix design_matrix(n_ld_snp, 2), subset_x;
    design_matrix.col(1).setOnes();
    design_matrix.col(0) = ref_ld.cwiseProduct(sample_size) / sample_size.mean();

    // SNPs with chi^2 < 30
    for (i = 0; i < n_ld_snp; i++) {
        if (chival(i) < thresh) subset_indx.push_back(i);
    }
    n_subset_snp = subset_indx.size();

    subset_chi.resize(n_subset_snp);
    subset_n.resize(n_subset_snp);
    subset_ref_ld.resize(n_subset_snp);
    subset_w_ld.resize(n_subset_snp);
    subset_wt.resize(n_subset_snp);
    subset_x.resize(n_subset_snp, 2);
    for (i = 0; i < n_subset_snp; i++) {
        subset_chi(i) = chival(subset_indx[i]);
        subset_n(i) = sample_size(subset_indx[i]);
        subset_ref_ld(i) = ref_ld(subset_indx[i]);
        subset_w_ld(i) = w_ld(subset_indx[i]);
        subset_wt(i) = wt_ttl(subset_indx[i]);
        subset_x.row(i) = design_matrix.row(subset_indx[i]);
    }

    // Iteratively reweighted least squares
    subset_wt = compute_irls(intercept_prior, h_prior, subset_x, subset_chi, subset_wt, subset_ref_ld, subset_w_ld, subset_n, ttl_mk_num, n_subset_snp, true, true);
    subset_wt = compute_irls(intercept_prior, h_prior, subset_x, subset_chi, subset_wt, subset_ref_ld, subset_w_ld, subset_n, ttl_mk_num, n_subset_snp, true, true);

    // Estimate intercept
    double intercept_posterior = 0.0;
    subset_wt = compute_irls(intercept_posterior, h_prior, subset_x, subset_chi, subset_wt, subset_ref_ld, subset_w_ld, subset_n, ttl_mk_num, n_subset_snp, true, true);

    // Iteratively reweighted least squares
    chival = chival - EigenVector::Ones(n_ld_snp) * intercept_posterior;
    wt_ttl = compute_irls(intercept_posterior, h_prior, design_matrix, chival, wt_ttl, ref_ld, w_ld, sample_size, ttl_mk_num, n_ld_snp, false, false);
    wt_ttl = compute_irls(intercept_posterior, h_prior, design_matrix, chival, wt_ttl, ref_ld, w_ld, sample_size, ttl_mk_num, n_ld_snp, false, false);

    // Estimate slope
    double h_posterior = 0.0;
    wt_ttl = compute_irls(intercept_posterior, h_posterior, design_matrix, chival, wt_ttl, ref_ld, w_ld, sample_size, ttl_mk_num, n_ld_snp, false, false);

    std::vector<double> ldsc_est(2);
    ldsc_est[0] = intercept_posterior;
    ldsc_est[1] = h_posterior;

    return ldsc_est;
}

EigenVector update_weights_gcov(double intercept1, double h1, double intercept2, double h2, double intercept_gcov, double gcov, int ttl_mk_num, int n_ld_snp, EigenVector ref_ld, EigenVector w_ld, EigenVector n1, EigenVector n2, EigenVector n_gcov) {
    int i = 0;
    if (h1 < 0.0) h1 = 0.0;
    if (h1 > 1.0) h1 = 1.0;
    if (h2 < 0.0) h2 = 0.0;
    if (h2 > 1.0) h2 = 1.0;
    if (gcov < -1.0) gcov = -1.0;
    if (gcov > 1.0) gcov = 1.0;
    for (i = 0; i < n_ld_snp; i++) {
        if (ref_ld(i) < 1.0) ref_ld(i) = 1.0;
        if (w_ld(i) < 1.0) w_ld(i) = 1.0;
    }

    double d1 = 0.0, d2 = 0.0, d3 = 0.0;
    EigenVector weights(n_ld_snp);

    for (i = 0; i < n_ld_snp; i++) {
        d1 = n1(i) * h1 * ref_ld(i) / (double)ttl_mk_num + intercept1;
        d2 = n2(i) * h2 * ref_ld(i) / (double)ttl_mk_num + intercept2;
        d3 = n_gcov(i) * gcov * ref_ld(i) / (double)ttl_mk_num + intercept_gcov;
        weights(i) = 1 / (w_ld(i) * (d1 * d2 + d3 * d3));
    }
    return weights;
}

EigenVector compute_irls_gcov(double& intercept_gcov, double& gcov, EigenMatrix design_matrix, EigenVector response, EigenVector wt, EigenVector ref_ld, EigenVector w_ld, EigenVector n_gcov, double intercept1, double hsq1, EigenVector n1, double intercept2, double hsq2, EigenVector n2, int ttl_mk_num, int n_ld_snp, bool intercept_flag, bool x_flag) {

    EigenVector weights;
    // design_matrix = design_matrix*sqrt(weights); response = response*sqrt(weights);
    wt = wt.cwiseSqrt();
    wt = wt / wt.sum();
    design_matrix.col(0) = design_matrix.col(0).cwiseProduct(wt);
    design_matrix.col(1) = design_matrix.col(1).cwiseProduct(wt);
    response = response.cwiseProduct(wt);
    // coefficients = (design_matrix' design_matrix)^-1 design_matrix' response
    if (intercept_flag) {
        EigenMatrix xt_x;
        EigenVector xt_y, b_coeff;
        xt_x = design_matrix.transpose() * design_matrix;
        xt_y = design_matrix.transpose() * response;
        b_coeff = xt_x.ldlt().solve(xt_y);
        // update h2
        gcov = b_coeff(0) * (double)ttl_mk_num / n_gcov.mean();
        intercept_gcov = b_coeff(1);
    } else {
        double xt_x = 0.0, xt_y = 0.0, b_coeff = 0.0;
        xt_x = design_matrix.col(0).transpose() * design_matrix.col(0);
        xt_y = design_matrix.col(0).transpose() * response;
        b_coeff = xt_y / xt_x;
        // update h2
        gcov = b_coeff * (double)ttl_mk_num / n_gcov.mean();
    }

    // weights
    if (x_flag) {
        weights = update_weights_gcov(intercept1, hsq1, intercept2, hsq2, intercept_gcov, gcov, ttl_mk_num, n_ld_snp, design_matrix.col(0), w_ld, n1, n2, n_gcov);
    } else {
        weights = update_weights_gcov(intercept1, hsq1, intercept2, hsq2, intercept_gcov, gcov, ttl_mk_num, n_ld_snp, ref_ld, w_ld, n1, n2, n_gcov);
    }
    return weights;
}

std::vector<double> est_gcov_trait_1_step(EigenVector zscore, EigenVector n_gcov, EigenVector ref_ld, EigenVector w_ld, double intercept1, double hsq1, EigenVector n1, double intercept2, double hsq2, EigenVector n2, int n_ld_snp, int ttl_mk_num) {

    // Estimate prior of the weights
    EigenVector denominator = ref_ld.cwiseProduct(n_gcov);
    double gcov_prior = zscore.mean() * (double)ttl_mk_num / denominator.mean();
    double intercept_gcov_prior = 0.0;

    EigenVector wt_ttl = update_weights_gcov(intercept1, hsq1, intercept2, hsq2, intercept_gcov_prior, gcov_prior, ttl_mk_num, n_ld_snp, ref_ld, w_ld, n1, n2, n_gcov);
    EigenMatrix design_matrix(n_ld_snp, 2);
    design_matrix.col(1).setOnes();
    design_matrix.col(0) = ref_ld.cwiseProduct(n_gcov) / n_gcov.mean();

    // Estimate intercept and slope by Iteratively reweighted least squares
    double intercept_gcov_posterior = 0.0, gcov_posterior = 0.0;

    wt_ttl = compute_irls_gcov(intercept_gcov_posterior, gcov_posterior, design_matrix, zscore, wt_ttl, ref_ld, w_ld, n_gcov, intercept1, hsq1, n1, intercept2, hsq2, n2, ttl_mk_num, n_ld_snp, true, false);
    wt_ttl = compute_irls_gcov(intercept_gcov_posterior, gcov_posterior, design_matrix, zscore, wt_ttl, ref_ld, w_ld, n_gcov, intercept1, hsq1, n1, intercept2, hsq2, n2, ttl_mk_num, n_ld_snp, true, false);
    wt_ttl = compute_irls_gcov(intercept_gcov_posterior, gcov_posterior, design_matrix, zscore, wt_ttl, ref_ld, w_ld, n_gcov, intercept1, hsq1, n1, intercept2, hsq2, n2, ttl_mk_num, n_ld_snp, true, false);

    std::vector<double> ldsc_est(2);
    ldsc_est[0] = intercept_gcov_posterior;
    ldsc_est[1] = gcov_posterior / sqrt(hsq1 * hsq2);
    return ldsc_est;
}

std::vector<std::string> MRAnalysis::read_snp_ldsc(std::map<std::string, int> ldsc_snp_name_map, std::vector<std::string> snp_name, std::vector<int> snp_remain, int& ttl_mk_num,
                                                   std::string ref_ld_dirt, std::string w_ld_dirt, std::vector<double>& ref_ld_vec, std::vector<double>& w_ld_vec) {
    int i = 0, nsnp = snp_remain.size();
    std::vector<std::string> ref_ld_snps, w_ld_snps;

    ref_ld_vec.clear();
    w_ld_vec.clear();
    // Read the total number of markers
    ttl_mk_num = read_ld_marker(ref_ld_dirt);
    // Read the reference LD scores
    ref_ld_snps = read_ld_score(ref_ld_dirt, ldsc_snp_name_map, nsnp, ref_ld_vec);
    // Read the weighted LD scores
    w_ld_snps = read_ld_score(w_ld_dirt, ldsc_snp_name_map, nsnp, w_ld_vec);
    // SNPs in common
    std::map<std::string, int> w_ld_snp_map;
    std::vector<std::string> cm_ld_snps;
    int n_ref_ld_snps = ref_ld_snps.size(), n_w_ld_snps = w_ld_snps.size();
    for (i = 0; i < n_w_ld_snps; i++)
        w_ld_snp_map.insert(std::pair<std::string, int>(w_ld_snps[i], i));
    for (i = 0; i < n_ref_ld_snps; i++) {
        if (w_ld_snp_map.find(ref_ld_snps[i]) != w_ld_snp_map.end()) {
            cm_ld_snps.push_back(ref_ld_snps[i]);
        }
    }

    return cm_ld_snps;
}

void MRAnalysis::reorder_snp_effect(std::vector<int> snp_remain, EigenMatrix& bhat_z, EigenMatrix& bhat_n, EigenMatrix snp_b, EigenMatrix snp_se, EigenMatrix snp_n,
                                    std::vector<std::vector<bool>>& snp_flag, std::vector<std::vector<bool>> snp_val_flag, std::vector<int>& nsnp_cm_trait,
                                    std::vector<std::string> cm_ld_snps, std::map<std::string, int> ldsc_snp_name_map,
                                    EigenVector& ref_ld, EigenVector& w_ld, std::vector<double> ref_ld_vec, std::vector<double> w_ld_vec, int ntrait) {
    // Re-order the variables
    int i = 0, j = 0, n_cm_ld_snps = cm_ld_snps.size(), snp_index = 0;
    std::map<std::string, int>::iterator iter;

    ref_ld.resize(n_cm_ld_snps);
    ref_ld.setZero(n_cm_ld_snps);
    w_ld.resize(n_cm_ld_snps);
    w_ld.setZero(n_cm_ld_snps);
    bhat_z.resize(n_cm_ld_snps, ntrait);
    bhat_z.setZero(n_cm_ld_snps, ntrait);
    bhat_n.resize(n_cm_ld_snps, ntrait);
    bhat_n.setZero(n_cm_ld_snps, ntrait);
    snp_flag.clear();
    snp_flag.resize(ntrait);
    for (i = 0; i < ntrait; i++) snp_flag[i].resize(n_cm_ld_snps);
    for (i = 0; i < n_cm_ld_snps; i++) {
        iter = ldsc_snp_name_map.find(cm_ld_snps[i]);
        snp_index = iter->second;
        ref_ld(i) = ref_ld_vec[snp_index];
        w_ld(i) = w_ld_vec[snp_index];
        for (j = 0; j < ntrait; j++) {
            snp_flag[j][i] = snp_val_flag[j][snp_remain[snp_index]];
            if (!snp_flag[j][i]) continue;
            nsnp_cm_trait[j]++;
            bhat_z(i, j) = snp_b(snp_remain[snp_index], j) / snp_se(snp_remain[snp_index], j);
            bhat_n(i, j) = snp_n(snp_remain[snp_index], j);
        }
    }
}

EigenMatrix MRAnalysis::ldsc_snp_h2(EigenMatrix bhat_z, EigenMatrix bhat_n, EigenVector ref_ld, EigenVector w_ld, std::vector<std::vector<bool>> snp_flag, std::vector<int> nsnp_cm_trait, int n_cm_ld_snps, int ttl_mk_num, std::vector<std::string> trait_name, int ntrait) {
    // Estimate SNP h2
    int i = 0, j = 0;
    std::vector<double> rst_ldsc(2);
    std::vector<std::vector<std::vector<double>>> ldsc_trait(3);
    EigenMatrix ldsc_var(ntrait, 2);
    int nsnp_ldsc_thresh = 5e5;

    for (i = 0; i < ntrait; i++) {
        // Remove missing value
        if (nsnp_cm_trait[i] < nsnp_ldsc_thresh)
            LOGGER.w(0, "Only " + std::to_string(nsnp_cm_trait[i]) + " are retained in the univariate LD score regression analysis for " + trait_name[i] + ". The estimate may not be accurate.");
        int k = 0, nsnp_buf = 0;
        EigenVector chi_val_buf(nsnp_cm_trait[i]), n_buf(nsnp_cm_trait[i]), ref_ld_buf(nsnp_cm_trait[i]), w_ld_buf(nsnp_cm_trait[i]);
        for (j = 0, k = 0; j < n_cm_ld_snps; j++) {
            if (!snp_flag[i][j]) continue;
            chi_val_buf(k) = bhat_z(j, i) * bhat_z(j, i);
            n_buf(k) = bhat_n(j, i);
            ref_ld_buf(k) = ref_ld(j);
            w_ld_buf(k) = w_ld(j);
            k++;
        }
        // h2
        rst_ldsc = est_hsq_trait_2_steps(chi_val_buf, n_buf, ref_ld_buf, w_ld_buf, nsnp_cm_trait[i], ttl_mk_num);
        ldsc_var(i, 0) = rst_ldsc[0];
        if (rst_ldsc[1] > 0) {
            ldsc_var(i, 1) = rst_ldsc[1];
            LOGGER.i(0, trait_name[i] + ": " + std::to_string(rst_ldsc[0]) + " " + std::to_string(rst_ldsc[1]));
        } else {
            LOGGER.e(0, "negative SNP heritability estimate for " + trait_name[i] + ". Exiting ...");
        }
    }
    return ldsc_var;
}

EigenMatrix MRAnalysis::ldsc_snp_rg(EigenMatrix ldsc_var_h2, EigenMatrix bhat_z, EigenMatrix bhat_n, EigenVector ref_ld, EigenVector w_ld, std::vector<std::vector<bool>> snp_flag, std::vector<int> trait_indx1, std::vector<int> trait_indx2, int n_cm_ld_snps, int ttl_mk_num, std::vector<std::string> trait_name) {
    // Estimate SNP rg
    int i = 0, nproc = trait_indx1.size();
    EigenMatrix ldsc_var_rg(nproc, 2);
    EigenVector gcov_n1n2(n_cm_ld_snps);
    std::vector<double> rst_ldsc(2);
    int nsnp_ldsc_thresh = 5e5;
    for (i = 0; i < nproc; i++) {
        int k = 0, n_cm_snps_buf = 0;
        std::vector<bool> snp_pair_flag(n_cm_ld_snps);
        for (k = 0; k < n_cm_ld_snps; k++) {
            snp_pair_flag[k] = snp_flag[trait_indx1[i]][k] && snp_flag[trait_indx2[i]][k];
            n_cm_snps_buf += snp_pair_flag[k];
        }
        if (n_cm_snps_buf < nsnp_ldsc_thresh)
            LOGGER.w(0, "Only " + std::to_string(n_cm_snps_buf) + " are retained in the bivariate LD score regression analysis for " + trait_name[trait_indx1[i]] + " and " + trait_name[trait_indx2[i]] + ". The estimate may not be accurate.");
        EigenVector gcov_z1z2(n_cm_snps_buf), gcov_n1n2_buf(n_cm_snps_buf), ref_ld_buf(n_cm_snps_buf), w_ld_buf(n_cm_snps_buf), n_buf_i(n_cm_snps_buf), n_buf_j(n_cm_snps_buf);
        int compact_index = 0;
        for (k = 0, compact_index = 0; k < n_cm_ld_snps; k++) {
            if (!snp_pair_flag[k]) continue;
            gcov_z1z2(compact_index) = bhat_z(k, trait_indx1[i]) * bhat_z(k, trait_indx2[i]);
            gcov_n1n2_buf(compact_index) = sqrt(bhat_n(k, trait_indx1[i]) * bhat_n(k, trait_indx2[i]));
            ref_ld_buf(compact_index) = ref_ld(k);
            w_ld_buf(compact_index) = w_ld(k);
            n_buf_i(compact_index) = bhat_n(k, trait_indx1[i]);
            n_buf_j(compact_index) = bhat_n(k, trait_indx2[i]);
            compact_index++;
        }
        rst_ldsc = est_gcov_trait_1_step(gcov_z1z2, gcov_n1n2_buf, ref_ld_buf, w_ld_buf,
                                         ldsc_var_h2(trait_indx1[i], 0), ldsc_var_h2(trait_indx1[i], 1), n_buf_i,
                                         ldsc_var_h2(trait_indx2[i], 0), ldsc_var_h2(trait_indx2[i], 1), n_buf_j, n_cm_snps_buf, ttl_mk_num);
        ldsc_var_rg(i, 0) = rst_ldsc[0];
        ldsc_var_rg(i, 1) = rst_ldsc[1];
    }
    return ldsc_var_rg;
}

bool MRAnalysis::mtcojo_ldsc(std::vector<std::vector<bool>> snp_val_flag, EigenMatrix snp_b, EigenMatrix snp_se, EigenMatrix snp_n, int ntrait,
                             std::vector<std::string> snp_name, std::vector<int> snp_remain, std::string ref_ld_dirt, std::string w_ld_dirt, std::vector<std::string> trait_name,
                             EigenMatrix& ldsc_intercept, EigenMatrix& ldsc_slope) {

    int i = 0, j = 0, nsnp = snp_remain.size();
    int ttl_mk_num = 0;
    std::vector<int> nsnp_cm_trait(ntrait);
    std::vector<double> ref_ld_vec, w_ld_vec;
    std::vector<std::string> cm_ld_snps;
    std::vector<std::vector<bool>> snp_flag;
    std::map<std::string, int> ldsc_snp_name_map;
    EigenVector ref_ld, w_ld;
    EigenMatrix bhat_z, bhat_n;
    bool proc_flag = true;

    // Initialize the parameters
    for (i = 0; i < nsnp; i++) {
        ldsc_snp_name_map.insert(std::pair<std::string, int>(snp_name[snp_remain[i]], i));
    }
    for (i = 0; i < ntrait; i++) nsnp_cm_trait[i] = 0;
    // Read the LD scores
    cm_ld_snps = read_snp_ldsc(ldsc_snp_name_map, snp_name, snp_remain, ttl_mk_num, ref_ld_dirt, w_ld_dirt, ref_ld_vec, w_ld_vec);
    // Re-order the SNP effects and LD scores
    reorder_snp_effect(snp_remain, bhat_z, bhat_n, snp_b, snp_se, snp_n, snp_flag, snp_val_flag, nsnp_cm_trait,
                       cm_ld_snps, ldsc_snp_name_map, ref_ld, w_ld, ref_ld_vec, w_ld_vec, ntrait);
    for (i = 0; i < ntrait; i++) {
        if (nsnp_cm_trait[i] == 0)
            LOGGER.e(0, "\nno SNP in common between the summary data and the LD score files. Please check.");
    }
    // Check the p-value
    for (i = 0; i < ntrait; i++) {
        double chi_val_buf = bhat_z.col(i).squaredNorm() / nsnp_cm_trait[i];
        if (chi_val_buf > 10) {
            proc_flag = false;
            return (proc_flag);
        }
    }
    // LDSC analysis
    int n_cm_ld_snps = cm_ld_snps.size();
    ldsc_intercept.resize(ntrait, ntrait);
    ldsc_slope.resize(ntrait, ntrait);
    // Estimate SNP h2
    LOGGER.i(0, "\nUnivariate LD score regression analysis to estimate SNP-based heritability ...");
    EigenMatrix ldsc_var_h2;
    ldsc_var_h2 = ldsc_snp_h2(bhat_z, bhat_n, ref_ld, w_ld, snp_flag, nsnp_cm_trait, n_cm_ld_snps, ttl_mk_num, trait_name, ntrait);
    for (i = 0; i < ntrait; i++) {
        ldsc_intercept(i, i) = ldsc_var_h2(i, 0);
        ldsc_slope(i, i) = ldsc_var_h2(i, 1);
    }
    // Estimate SNP rg
    LOGGER.i(0, "Bivariate LD score regression analysis to estimate genetic correlation between each pair of traits ...");
    int k = 0, nproc = ntrait * (ntrait - 1) / 2;
    EigenMatrix ldsc_var_rg;
    std::vector<int> trait_indx1(nproc), trait_indx2(nproc);
    for (i = 0, k = 0; i < (ntrait - 1); i++) {
        for (j = i + 1; j < ntrait; j++, k++) {
            trait_indx1[k] = i;
            trait_indx2[k] = j;
        }
    }
    ldsc_var_rg = ldsc_snp_rg(ldsc_var_h2, bhat_z, bhat_n, ref_ld, w_ld, snp_flag, trait_indx1, trait_indx2, n_cm_ld_snps, ttl_mk_num, trait_name);
    for (i = 0; i < nproc; i++) {
        ldsc_intercept(trait_indx1[i], trait_indx2[i]) = ldsc_intercept(trait_indx2[i], trait_indx1[i]) = ldsc_var_rg(i, 0);
        ldsc_slope(trait_indx1[i], trait_indx2[i]) = ldsc_slope(trait_indx2[i], trait_indx1[i]) = ldsc_var_rg(i, 1);
    }
    // Print the intercept of rg
    std::stringstream ss;
    LOGGER.i(0, "Intercept:");
    for (i = 0; i < ntrait; i++) {
        ss.str("");
        for (j = 0; j < ntrait; j++)
            ss << ldsc_intercept(i, j) << " ";
        LOGGER.i(0, ss.str());
    }
    LOGGER.i(0, "rg:");
    for (i = 0; i < ntrait; i++) {
        ss.str("");
        for (j = 0; j < ntrait; j++)
            ss << ldsc_slope(i, j) << " ";
        LOGGER.i(0, ss.str());
    }
    LOGGER.i(0, "The LD score regression analyses completed.");

    return (proc_flag);
}

EigenMatrix mtcojo_cond_single_covar(EigenVector bzy, EigenVector bzy_se, EigenMatrix bzx, EigenMatrix bzx_se, double bxy, EigenMatrix ldsc_intercept, EigenMatrix ldsc_slope, int nsnp) {
    int i = 0;
    double var_bzx_buf = 0.0, cov_bzx_bzy = 0.0;
    EigenMatrix mtcojo_est(nsnp, 3);

    for (i = 0; i < nsnp; i++) {
        mtcojo_est(i, 0) = bzy(i) - bzx(i, 0) * bxy;
        var_bzx_buf = bxy * bxy * bzx_se(i, 0) * bzx_se(i, 0);
        cov_bzx_bzy = bxy * ldsc_intercept(0, 1) * bzx_se(i, 0) * bzy_se(i);
        mtcojo_est(i, 1) = sqrt(bzy_se(i) * bzy_se(i) + var_bzx_buf - 2 * cov_bzx_bzy);
        mtcojo_est(i, 2) = distributions::chi_square_upper_sentinel(mtcojo_est(i, 0) * mtcojo_est(i, 0) / mtcojo_est(i, 1) / mtcojo_est(i, 1), 1);
    }

    return mtcojo_est;
}

EigenMatrix mtcojo_cond_multiple_covars(EigenVector bzy, EigenVector bzy_se, EigenMatrix bzx, EigenMatrix bzx_se, EigenVector bxy, EigenMatrix ldsc_intercept, EigenMatrix ldsc_slope, EigenVector vp_trait, int nsnp, int ncovar) {
    int i = 0, j = 0;

    double var_bzx_buf = 0.0, cov_bzx_bzy = 0.0;
    EigenVector bjxy(ncovar);
    Eigen::MatrixXd d_mat = Eigen::MatrixXd::Zero(ncovar, ncovar), r_mat = Eigen::MatrixXd::Identity(ncovar, ncovar);

    for (i = 0; i < ncovar; i++) {
        d_mat(i, i) = sqrt(ldsc_slope(i + 1, i + 1) * vp_trait(i + 1));
        for (j = 1; j < ncovar; j++) {
            if (i == j) continue;
            r_mat(i, j) = r_mat(j, i) = ldsc_slope(i + 1, j + 1);
        }
    }

    bjxy = d_mat.ldlt().solve(r_mat.ldlt().solve(d_mat * bxy));

    double weighted_sum = 0.0;
    EigenVector bjxy_buf(ncovar), se_bzx_bzy(ncovar);
    EigenMatrix bzx_se_buf = Eigen::MatrixXd::Zero(ncovar, ncovar), bzx_intercept = Eigen::MatrixXd::Identity(ncovar, ncovar);
    for (i = 0; i < (ncovar - 1); i++) {
        for (j = i + 1; j < ncovar; j++) {
            bzx_intercept(i, j) = bzx_intercept(j, i) = ldsc_intercept(i + 1, j + 1);
        }
    }

    EigenMatrix mtcojo_est(nsnp, 3);
    for (i = 0; i < nsnp; i++) {
        weighted_sum = 0.0;
        cov_bzx_bzy = 0.0;
        for (j = 0; j < ncovar; j++) {
            weighted_sum += bzx(i, j) * bjxy(j);
            bzx_se_buf(j, j) = bzx_se(i, j);
            cov_bzx_bzy += bzx_se(i, j) * bzy_se(i) * bjxy(j) * ldsc_intercept(0, j + 1);
        }
        var_bzx_buf = (bjxy.transpose() * bzx_se_buf * bzx_intercept * bzx_se_buf * bjxy)(0, 0);
        mtcojo_est(i, 0) = bzy(i) - weighted_sum;
        mtcojo_est(i, 1) = sqrt(bzy_se(i) * bzy_se(i) + var_bzx_buf - 2 * cov_bzx_bzy);
        mtcojo_est(i, 2) = distributions::chi_square_upper_sentinel(mtcojo_est(i, 0) * mtcojo_est(i, 0) / mtcojo_est(i, 1) / mtcojo_est(i, 1), 1);
    }

    return mtcojo_est;
}

void mtcojo_cond_output(std::string output_file, std::vector<std::string> snp_name, std::vector<int> snp_remain, std::vector<std::string> snp_a1, std::vector<std::string> snp_a2, EigenVector snp_freq, EigenVector snp_b, EigenVector snp_se, EigenVector snp_pval, EigenMatrix mtcojo_est, EigenVector snp_n, int nsnp) {

    int i = 0, snpindx = 0;
    std::ofstream ofile(output_file.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + output_file + "] to write.");

    ofile << "SNP\tA1\tA2\tfreq\tb\tse\tp\tN\tbC\tbC_se\tbC_pval" << std::endl;
    for (i = 0; i < nsnp; i++) {
        snpindx = snp_remain[i];
        ofile << snp_name[snpindx] << "\t" << snp_a1[snpindx] << "\t" << snp_a2[snpindx] << "\t" << snp_freq[snpindx]
              << "\t" << snp_b[snpindx] << "\t" << snp_se[snpindx] << "\t" << snp_pval[snpindx] << "\t"
              << snp_n[snpindx] << "\t" << mtcojo_est(i, 0) << "\t" << mtcojo_est(i, 1) << "\t" << mtcojo_est(i, 2) << "\t" << std::endl;
    }
    ofile.close();
}

void MRAnalysis::mtcojo(std::string mtcojo_bxy_file, std::string ref_ld_dirt, std::string w_ld_dirt, double freq_thresh, double gwas_thresh, int clump_wind_size, double clump_r2_thresh, double std_heidi_thresh, double global_heidi_thresh, double ld_fdr_thresh, int nsnp_gsmr, int gsmr_beta_version) {
    if (gsmr_beta_version) {
        n_gsmr_rst_item_ = 5;
        gsmr_beta_version_ = 1;
    } else {
        n_gsmr_rst_item_ = 4;
        gsmr_beta_version_ = 0;
    }

    int i = 0, j = 0, nsnp = meta_remain_snp_.size(), ncovar = covar_pheno_name_.size();
    std::vector<bool> snp_pair_flag(nsnp);
    std::vector<std::string> afsnps;
    EigenVector bxy_est(ncovar);
    bxy_est.setConstant(-999999.0);

    // Read the bxy
    if (!mtcojo_bxy_file.empty()) bxy_est = read_external_bxy(mtcojo_bxy_file, covar_pheno_name_);

    // Calculate allele frequency
    if (mu_.empty()) calcu_mu();
    LOGGER.i(0, "Checking the difference in allele frequency between the GWAS summary datasets and the LD reference sample...");
    afsnps = remove_freq_diff_snps(meta_snp_name_, meta_remain_snp_, snp_name_map_, mu_, meta_snp_freq_, snp_val_flag_, ncovar + 1, freq_thresh, out_);
    // Update SNPs set
    if (afsnps.size() > 0) {
        mr::update_id_map_rm(afsnps, snp_name_map_, include_);
        update_mtcojo_snp_rm(afsnps, meta_snp_name_map_, meta_remain_snp_);
    }
    // Remove monomorphic SNPs
    afsnps = remove_mono_snps(snp_name_map_, mu_, out_);
    // Update SNPs set
    if (afsnps.size() > 0) {
        mr::update_id_map_rm(afsnps, snp_name_map_, include_);
        update_mtcojo_snp_rm(afsnps, meta_snp_name_map_, meta_remain_snp_);
    }

    // The filters above compact meta_remain_snp_, so the SNP scans below must use
    // the surviving count rather than the count from before QC.
    nsnp = meta_remain_snp_.size();
    snp_pair_flag.resize(nsnp);

    // Only keep the AF for the target trait
    int nsnp_freq = meta_snp_freq_.size();
    meta_snp_freq_.conservativeResize(nsnp_freq, 1);

    // LDSC analysis to estimate h2 and rg
    EigenMatrix ldsc_intercept, ldsc_slope;
    std::vector<std::string> trait_name;
    trait_name.push_back(target_pheno_name_);
    trait_name.insert(trait_name.end(), covar_pheno_name_.begin(), covar_pheno_name_.end());

    bool proc_flag = true;
    proc_flag = mtcojo_ldsc(snp_val_flag_, meta_snp_b_, meta_snp_se_, meta_snp_n_o_, ncovar + 1, meta_snp_name_, meta_remain_snp_, ref_ld_dirt, w_ld_dirt, trait_name, ldsc_intercept, ldsc_slope);
    if (!proc_flag) {
        if (ncovar == 1) {
            ldsc_intercept.setZero(ncovar + 1, ncovar + 1);
            ldsc_slope.setZero(ncovar + 1, ncovar + 1);
            LOGGER.e(0, "not enough SNPs to perform the univariate LD score regression analysis. The mtCOJO analysis will be conducted assuming no sample overlap between the GWAS data for the target and covariate traits.");
        } else {
            LOGGER.e(0, "not enough SNPs to perform the univariate and bivariate LD score regression analyses. The mtCOJO analysis requires SNP-based heritability from univariate LD score regression analysis and genetic correlation from bivariate LD score regression analysis.");
        }
    }

    // GSMR analysis
    std::vector<double> gsmr_rst(n_gsmr_rst_item_);
    std::stringstream ss_pleio;
    bool pleio_flag = false;
    for (i = 1; i <= ncovar; i++) {
        if (fabs(bxy_est(i - 1)) < 100) continue;
        std::string pleio_snps = "";
        std::vector<std::string> snp_instru;
        std::string err_msg;
        LOGGER.i(0, "\nGSMR analysis for covariate #" + std::to_string(i) + " (" + trait_name[i] + ")" + " ...");
        for (j = 0; j < nsnp; j++) snp_pair_flag[j] = snp_val_flag_[0][meta_remain_snp_[j]] && snp_val_flag_[i][meta_remain_snp_[j]];
        gsmr_rst = gsmr_meta(snp_instru, meta_snp_b_.col(i), meta_snp_se_.col(i), meta_snp_pval_.col(i), meta_snp_b_.col(0), meta_snp_se_.col(0), meta_snp_pval_.col(0), 0, snp_pair_flag, gwas_thresh, clump_wind_size, clump_r2_thresh, std_heidi_thresh, global_heidi_thresh, ld_fdr_thresh, nsnp_gsmr, pleio_snps, err_msg);
        if (std::isnan(gsmr_rst[3])) {
            LOGGER.w(0, err_msg);
            LOGGER.i(0, "bxy is estimated from rg.");
            bxy_est(i - 1) = ldsc_slope(i, 0) * sqrt(ldsc_slope(0, 0) / ldsc_slope(i, i));
            LOGGER.i(0, "bxy " + std::to_string(gsmr_rst[0]) + " " + std::to_string(gsmr_rst[1]));
        }
        // Saving pleiotropic SNPs
        if (pleio_snps.size() > 0) {
            ss_pleio << covar_pheno_name_[i - 1] << " " << target_pheno_name_ << " " << pleio_snps << std::endl;
            pleio_flag = true;
        }
        bxy_est(i - 1) = gsmr_rst[0];
        LOGGER.i(0, "bxy " + std::to_string(gsmr_rst[0]) + " " + std::to_string(gsmr_rst[1]));
        LOGGER.i(0, "GSMR analysis for covariate #" + std::to_string(i) + " (" + trait_name[i] + ") completed.");
    }
    if (pleio_flag) {
        std::string pleio_snpfile = out_ + ".pleio_snps";
        std::ofstream o_pleio_snp(pleio_snpfile.c_str());
        if (!o_pleio_snp) LOGGER.e(0, "cannot open file [" + pleio_snpfile + "] to write pleiotropic SNPs.");
        o_pleio_snp << ss_pleio.str();
        o_pleio_snp.close();
        LOGGER.i(0, "The pleiotropic SNPs filtered by HEIDI-outlier analysis have been saved in [" + pleio_snpfile + "].");
    }

    // mtcojo analysis
    // SNPs in common across the whole traits
    int n_buf = 0;
    std::vector<std::string> snp_buf;
    for (i = 0; i < nsnp; i++) {
        n_buf = 0;
        for (j = 0; j < ncovar + 1; j++) n_buf += snp_val_flag_[j][meta_remain_snp_[i]];
        if (n_buf < ncovar + 1) continue;
        snp_buf.push_back(meta_snp_name_[meta_remain_snp_[i]]);
    }
    mr::update_id_map_kp(snp_buf, meta_snp_name_map_, meta_remain_snp_);

    nsnp = meta_remain_snp_.size();
    EigenVector snp_bzy(nsnp), snp_bzy_se(nsnp);
    EigenMatrix mtcojo_est, snp_bzx(nsnp, ncovar), snp_bzx_se(nsnp, ncovar);
    for (i = 0; i < nsnp; i++) {
        snp_bzy(i) = meta_snp_b_(meta_remain_snp_[i], 0);
        snp_bzy_se(i) = meta_snp_se_(meta_remain_snp_[i], 0);
        for (j = 0; j < ncovar; j++) {
            snp_bzx(i, j) = meta_snp_b_(meta_remain_snp_[i], j + 1);
            snp_bzx_se(i, j) = meta_snp_se_(meta_remain_snp_[i], j + 1);
        }
    }

    LOGGER.i(0, "\nmtCOJO analysis ...");
    LOGGER.i(0, "There are " + std::to_string(nsnp) + " SNPs in common between the target trait and all the covariate trait(s).");
    if (ncovar == 1) {
        mtcojo_est = mtcojo_cond_single_covar(snp_bzy, snp_bzy_se, snp_bzx, snp_bzx_se, bxy_est(0), ldsc_intercept, ldsc_slope, nsnp);
    } else {
        mtcojo_est = mtcojo_cond_multiple_covars(snp_bzy, snp_bzy_se, snp_bzx, snp_bzx_se, bxy_est, ldsc_intercept, ldsc_slope, meta_vp_trait_, nsnp, ncovar);
    }

    // Output
    std::string output_filename = out_ + ".mtcojo.cma";
    LOGGER.i(0, "Saving the mtCOJO analysis results of " + std::to_string(nsnp) + " remaining SNPs to [" + output_filename + "] ...");
    LOGGER.i(0, "mtCOJO analysis completed.");
    mtcojo_cond_output(output_filename, meta_snp_name_, meta_remain_snp_, meta_snp_a1_, meta_snp_a2_, meta_snp_freq_, meta_snp_b_.col(0), meta_snp_se_.col(0), meta_snp_pval_.col(0), mtcojo_est, meta_snp_n_o_.col(0), nsnp);
}

static MROptions mtcojo_options;

int MTCOJO::register_option(std::map<std::string, std::vector<std::string>>& options_in) {
    auto iter = options_in.find("--mtcojo-file");
    if (iter == options_in.end()) return 0;
    if (iter->second.size() != 1) LOGGER.e(0, "--mtcojo-file requires one trait-list file.");
    std::string mtcojo_list = iter->second[0];
    options_in.erase(iter);
    mtcojo_options = consume_common_mr_options(options_in);
    mtcojo_options.mtcojo_list_ = mtcojo_list;
    iter = options_in.find("--mtcojo-bxy");
    if (iter != options_in.end()) {
        if (iter->second.size() == 1) mtcojo_options.mtcojo_bxy_file_ = iter->second[0];
        options_in.erase(iter);
    }
    return 1;
}

void MTCOJO::process_main() {
    MTCOJO analysis(mtcojo_options.out_);
    analysis.read_mtcojofile(mtcojo_options.mtcojo_list_, mtcojo_options.gwas_thresh_, mtcojo_options.nsnp_gsmr_);
    analysis.mtcojo(
        mtcojo_options.mtcojo_bxy_file_,
        mtcojo_options.ref_ld_dir_,
        mtcojo_options.w_ld_dir_,
        mtcojo_options.freq_thresh_,
        mtcojo_options.gwas_thresh_,
        mtcojo_options.clump_wind_size_,
        mtcojo_options.clump_r2_thresh_,
        mtcojo_options.std_heidi_thresh_,
        mtcojo_options.global_heidi_thresh_,
        mtcojo_options.ld_fdr_thresh_,
        mtcojo_options.nsnp_gsmr_,
        mtcojo_options.gsmr_beta_version_);
}
