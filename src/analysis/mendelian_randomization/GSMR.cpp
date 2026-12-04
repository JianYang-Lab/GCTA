#include "analysis/mendelian_randomization/GSMR.h"

#include "analysis/mendelian_randomization/MRAnalysis.h"

#include "data/summary/SummaryData.h"

#include "infra/Logger.h"
#include "infra/zfstream.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <ios>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

void update_id_map_kp_by_map(const std::map<std::string, int>& id_list_map, std::map<std::string, int>& id_map, std::vector<int>& keep) {
    int i = 0;
    std::map<std::string, int> id_map_buf(id_map);
    for (const auto& entry : id_list_map) {
        const auto iter_buf = id_map_buf.find(entry.first);
        if (iter_buf == id_map_buf.end()) continue;
        id_map_buf.erase(iter_buf);
    }
    for (auto iter = id_map_buf.begin(); iter != id_map_buf.end(); ++iter) id_map.erase(iter->first);

    keep.clear();
    for (const auto& entry : id_map) keep.push_back(entry.second);
    std::stable_sort(keep.begin(), keep.end());
}
void MRAnalysis::read_gsmrfile(std::string expo_file_list, std::string outcome_file_list, double gwas_thresh, int nsnp_gsmr, int gsmr_so_alg) {
    int i = 0, j = 0;
    double pval_thresh = gsmr_so_alg >= 0 ? 1.0 : gwas_thresh;
    std::vector<std::string> expo_gwas_file, outcome_gwas_file, gwas_data_file, pheno_name_buf;
    std::vector<double> popu_prev_buf, smpl_prev_buf;

    // Read the SNPs
    // Exposure
    LOGGER.i(0, "\nReading GWAS summary data for exposure(s) from [" + expo_file_list + "].");
    popu_prev_buf.clear();
    smpl_prev_buf.clear();
    pheno_name_buf.clear();
    read_gsmr_file_list(expo_file_list, pheno_name_buf, expo_gwas_file, popu_prev_buf, smpl_prev_buf);
    meta_popu_prev_ = popu_prev_buf;
    meta_smpl_prev_ = smpl_prev_buf;
    gwas_trait_name_ = pheno_name_buf;
    gwas_data_file = expo_gwas_file;

    expo_num_ = pheno_name_buf.size();

    std::vector<std::string> snplist;
    std::map<std::string, int> gws_snp_name_map;
    for (i = 0; i < expo_num_; i++) {
        if (expo_gwas_file[i].substr(expo_gwas_file[i].length() - 3, 3) != ".gz")
            snplist = read_snp_metafile_txt(expo_gwas_file[i], gws_snp_name_map, pval_thresh);
        else
            snplist = read_snp_metafile_gz(expo_gwas_file[i], gws_snp_name_map, pval_thresh);
        if (i == 0) init_meta_snp_map(snplist, meta_snp_name_map_, meta_snp_name_, meta_remain_snp_);
        else update_meta_snp_map(snplist, meta_snp_name_map_, meta_snp_name_, meta_remain_snp_, true);
    }

    // Outcome
    LOGGER.i(0, "Reading GWAS summary data for outcome(s) from [" + outcome_file_list + "].");
    popu_prev_buf.clear();
    smpl_prev_buf.clear();
    pheno_name_buf.clear();
    read_gsmr_file_list(outcome_file_list, pheno_name_buf, outcome_gwas_file, popu_prev_buf, smpl_prev_buf);
    meta_popu_prev_.insert(meta_popu_prev_.end(), popu_prev_buf.begin(), popu_prev_buf.end());
    meta_smpl_prev_.insert(meta_smpl_prev_.end(), smpl_prev_buf.begin(), smpl_prev_buf.end());
    gwas_trait_name_.insert(gwas_trait_name_.end(), pheno_name_buf.begin(), pheno_name_buf.end());
    gwas_data_file.insert(gwas_data_file.end(), outcome_gwas_file.begin(), outcome_gwas_file.end());

    outcome_num_ = pheno_name_buf.size();

    std::map<std::string, int> outcome_snp_name_map;
    std::vector<std::string> outcome_snp_name;
    std::vector<int> outcome_remain_snp;
    for (i = 0; i < outcome_num_; i++) {
        if (outcome_gwas_file[i].substr(outcome_gwas_file[i].length() - 3, 3) != ".gz")
            snplist = read_snp_metafile_txt(outcome_gwas_file[i], gws_snp_name_map, pval_thresh);
        else
            snplist = read_snp_metafile_gz(outcome_gwas_file[i], gws_snp_name_map, pval_thresh);
        update_meta_snp_list(snplist, meta_snp_name_map_);
        if (i == 0) init_meta_snp_map(snplist, outcome_snp_name_map, outcome_snp_name, outcome_remain_snp);
        else update_meta_snp_map(snplist, outcome_snp_name_map, outcome_snp_name, outcome_remain_snp, false);
    }
    // SNPs in common between exposures and outcomes
    mr::update_id_map_kp(outcome_snp_name, meta_snp_name_map_, meta_remain_snp_);

    // Keep significant SNPs
    update_id_map_kp_by_map(gws_snp_name_map, meta_snp_name_map_, meta_remain_snp_);
    // Initialization of variables
    int nsnp = meta_snp_name_map_.size(), npheno = expo_num_ + outcome_num_;
    std::vector<std::vector<std::string>> snp_a1, snp_a2;
    EigenMatrix snp_freq;

    init_gwas_variable(snp_a1, snp_a2, snp_freq, meta_snp_b_, meta_snp_se_, meta_snp_pval_, meta_snp_n_o_, npheno, nsnp);

    // reset SNP variables
    update_meta_snp(meta_snp_name_map_, meta_snp_name_, meta_remain_snp_);

    LOGGER.i(0, std::to_string(nsnp) + " genome-wide significant SNPs in common between the exposure(s) and the outcome(s).");
    if (nsnp < nsnp_gsmr) LOGGER.e(0, "not enough SNPs to perform the GSMR analysis.");

    // Reading the summary data
    meta_vp_trait_.resize(npheno);
    snp_val_flag_.clear();
    snp_val_flag_.resize(npheno);
    for (i = 0; i < npheno; i++) {
        snp_val_flag_[i].resize(nsnp);
        for (j = 0; j < nsnp; j++) snp_val_flag_[i][j] = false;
    }

    // Summary data
    for (i = 0; i < npheno; i++) {
        EigenVector snp_freq_buf(nsnp), snp_b_buf(nsnp), snp_se_buf(nsnp), snp_pval_buf(nsnp), snp_n_buf(nsnp);
        if (gwas_data_file[i].substr(gwas_data_file[i].length() - 3, 3) != ".gz")
            meta_vp_trait_[i] = read_single_metafile_txt(gwas_data_file[i], meta_snp_name_map_, snp_a1[i], snp_a2[i], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, snp_val_flag_[i]);
        else meta_vp_trait_[i] = read_single_metafile_gz(gwas_data_file[i], meta_snp_name_map_, snp_a1[i], snp_a2[i], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, snp_val_flag_[i]);
        if (meta_vp_trait_[i] < 0) LOGGER.e(0, "negative phenotypic variance of trait " + gwas_trait_name_[i] + ".");
        snp_freq.col(i) = snp_freq_buf;
        meta_snp_b_.col(i) = snp_b_buf;
        meta_snp_se_.col(i) = snp_se_buf;
        meta_snp_pval_.col(i) = snp_pval_buf;
        meta_snp_n_o_.col(i) = snp_n_buf;
    }

    // QC of SNPs
    LOGGER.i(0, "Filtering out SNPs with multiple alleles or missing value ...");
    std::vector<std::string> badsnps;
    badsnps = remove_bad_snps(meta_snp_name_, meta_remain_snp_, snp_val_flag_, snp_a1, snp_a2, snp_freq, meta_snp_b_, meta_snp_se_, meta_snp_pval_, meta_snp_n_o_,
                              snp_name_map_, allele1_, allele2_, outcome_num_, expo_num_, out_);
    if (badsnps.size() > 0) {
        mr::update_id_map_rm(badsnps, snp_name_map_, include_);
        update_mtcojo_snp_rm(badsnps, meta_snp_name_map_, meta_remain_snp_);
    }

    // For output
    meta_snp_a1_ = snp_a1[0];
    meta_snp_a2_ = snp_a2[0];
    meta_snp_freq_ = snp_freq;

    nsnp = meta_remain_snp_.size();
    if (nsnp < 1) LOGGER.e(0, "no SNP is retained for the GSMR analysis.");
    else LOGGER.i(0, std::to_string(nsnp) + " SNPs are retained after filtering.");

    // Only keep SNPs with p-value < threshold
    std::vector<std::string> keptsnps;
    keptsnps = filter_meta_snp_pval(meta_snp_name_, meta_remain_snp_, meta_snp_pval_, 0, npheno, snp_val_flag_, gwas_thresh);
    if (keptsnps.size() > 0) {
        mr::update_id_map_kp(keptsnps, snp_name_map_, include_);
    }

    std::stringstream ss;
    ss << std::scientific << std::setprecision(1) << gwas_thresh;
    LOGGER.i(0, std::to_string(include_.size()) + " genome-wide significant SNPs with p < " + ss.str() + " are in common among the exposure(s), the outcome(s) and the LD reference sample.\n");
}

EigenMatrix MRAnalysis::rho_sample_overlap(std::vector<std::vector<bool>> snp_val_flag, EigenMatrix snp_b, EigenMatrix snp_se, EigenMatrix snp_pval, EigenMatrix snp_n, int nexpo, int noutcome,
                                           std::vector<std::string> snp_name, std::vector<int> snp_remain, std::string ref_ld_dirt, std::string w_ld_dirt, std::vector<std::string> trait_name, int gsmr_so_alg) {

    int i = 0, j = 0;
    EigenMatrix ldsc_intercept(nexpo, noutcome);
    for (i = 0; i < nexpo; i++)
        for (j = 0; j < noutcome; j++)
            ldsc_intercept(i, j) = 0.0;
    switch (gsmr_so_alg) {
    case 0: {
        ldsc_intercept = sample_overlap_ldsc(snp_val_flag, snp_b, snp_se, snp_n, nexpo, noutcome,
                                             snp_name, snp_remain, ref_ld_dirt, w_ld_dirt, trait_name);
        break;
    }
    case 1: {
        ldsc_intercept = sample_overlap_rb(snp_val_flag, snp_b, snp_se, snp_pval, snp_n, nexpo, noutcome,
                                           snp_name, snp_remain, trait_name);
        break;
    }
    }
    return ldsc_intercept;
}

EigenMatrix MRAnalysis::sample_overlap_ldsc(std::vector<std::vector<bool>> snp_val_flag, EigenMatrix snp_b, EigenMatrix snp_se, EigenMatrix snp_n, int nexpo, int noutcome,
                                            std::vector<std::string> snp_name, std::vector<int> snp_remain, std::string ref_ld_dirt, std::string w_ld_dirt, std::vector<std::string> trait_name) {

    int i = 0, j = 0, ttl_mk_num = 0.0, ntrait = nexpo + noutcome, nsnp = snp_remain.size();
    std::vector<int> nsnp_cm_trait(ntrait);
    std::vector<double> ref_ld_vec, w_ld_vec;
    std::vector<std::string> cm_ld_snps;
    std::vector<std::vector<bool>> snp_flag;
    std::map<std::string, int> ldsc_snp_name_map;
    EigenVector ref_ld, w_ld;
    EigenMatrix bhat_z, bhat_n, ldsc_intercept(nexpo, noutcome);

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
    // Estimate sample overlap
    LOGGER.i(0, "LD score regression analysis to estimate sample overlap between each pair of exposure and outcome ...");
    int n_cm_ld_snps = cm_ld_snps.size();
    std::vector<double> rst_ldsc(2);

    // Univariate LDSC analysis
    LOGGER.i(0, "Univariate LD score regression analysis ...");
    EigenMatrix ldsc_var_h2;
    ldsc_var_h2 = ldsc_snp_h2(bhat_z, bhat_n, ref_ld, w_ld, snp_flag, nsnp_cm_trait, n_cm_ld_snps, ttl_mk_num, trait_name, ntrait);

    // Bivariate LDSC analysis
    LOGGER.i(0, "Bivariate LD score regression analysis ...");
    int k = 0, nproc = nexpo * noutcome;
    EigenMatrix ldsc_var_rg;
    std::vector<int> trait_indx1(nproc), trait_indx2(nproc);
    for (i = 0, k = 0; i < nexpo; i++) {
        for (j = 0; j < noutcome; j++, k++) {
            trait_indx1[k] = i;
            trait_indx2[k] = j + nexpo;
        }
    }
    ldsc_var_rg = ldsc_snp_rg(ldsc_var_h2, bhat_z, bhat_n, ref_ld, w_ld, snp_flag, trait_indx1, trait_indx2, n_cm_ld_snps, ttl_mk_num, trait_name);
    for (i = 0, k = 0; i < nexpo; i++) {
        for (j = 0; j < noutcome; j++, k++) {
            ldsc_intercept(i, j) = ldsc_var_rg(i, 0);
        }
    }

    // Print the intercept of rg
    std::stringstream ss;
    LOGGER.i(0, "Intercept:");
    for (i = 0; i < nexpo; i++) {
        ss.str("");
        ss << trait_name[i] << ": ";
        for (j = 0; j < noutcome; j++)
            ss << ldsc_intercept(i, j) << " ";
        LOGGER.i(0, ss.str());
    }
    LOGGER.i(0, "LD score regression analysis completed.");

    return ldsc_intercept;
}

EigenMatrix MRAnalysis::sample_overlap_rb(std::vector<std::vector<bool>> snp_val_flag, EigenMatrix snp_b, EigenMatrix snp_se, EigenMatrix snp_pval, EigenMatrix snp_n, int nexpo, int noutcome,
                                          std::vector<std::string> snp_name, std::vector<int> snp_remain, std::vector<std::string> trait_name) {

    int i = 0, j = 0, k = 0, nproc = nexpo * noutcome, nsnp = snp_remain.size();
    double pval_thresh = 0.01;
    EigenMatrix ldsc_intercept(nexpo, noutcome);
    std::vector<int> trait_indx1(nproc), trait_indx2(nproc);

    // Estimate sample overlap
    LOGGER.i(0, "Using correlation of SNP effects to estimate sample overlap between each pair of exposure and outcome ...");
    // Initialize the variable
    for (i = 0, k = 0; i < nexpo; i++) {
        for (j = 0; j < noutcome; j++, k++) {
            trait_indx1[k] = i;
            trait_indx2[k] = j + nexpo;
        }
    }

    for (i = 0; i < nproc; i++) {
        // SNPs in common
        int n_cm_snps_buf = 0;
        std::vector<bool> snp_pair_flag(nsnp);
        for (k = 0; k < nsnp; k++) {
            snp_pair_flag[k] = snp_val_flag[trait_indx1[i]][snp_remain[k]] && snp_val_flag[trait_indx2[i]][snp_remain[k]];
            if (!snp_pair_flag[k]) continue;
            if (snp_pval(snp_remain[k], trait_indx1[i]) < pval_thresh || snp_pval(snp_remain[k], trait_indx2[i]) < pval_thresh)
                snp_pair_flag[k] = 0;
            n_cm_snps_buf += snp_pair_flag[k];
        }
        // Estimate cor(b1, b2)
        EigenVector bhat1_zscore(n_cm_snps_buf), bhat2_zscore(n_cm_snps_buf);
        for (k = 0, j = 0; k < nsnp; k++) {
            if (!snp_pair_flag[k]) continue;
            bhat1_zscore(j) = snp_b(snp_remain[k], trait_indx1[i]) / snp_se(snp_remain[k], trait_indx1[i]);
            bhat2_zscore(j) = snp_b(snp_remain[k], trait_indx2[i]) / snp_se(snp_remain[k], trait_indx2[i]);
            j++;
        }

        double average1 = bhat1_zscore.mean(), average2 = bhat2_zscore.mean();
        bhat1_zscore = bhat1_zscore - average1 * Eigen::VectorXd::Ones(n_cm_snps_buf);
        bhat2_zscore = bhat2_zscore - average2 * Eigen::VectorXd::Ones(n_cm_snps_buf);
        double sd1 = bhat1_zscore.norm(), sd2 = bhat2_zscore.norm();
        ldsc_intercept(trait_indx1[i], trait_indx2[i] - nexpo) = bhat1_zscore.dot(bhat2_zscore) / (sd1 * sd2);
    }

    // Print the correlation
    std::stringstream ss;
    LOGGER.i(0, "Correlation:");
    for (i = 0; i < nexpo; i++) {
        ss.str("");
        ss << trait_name[i] << ": ";
        for (j = 0; j < noutcome; j++)
            ss << ldsc_intercept(i, j) << " ";
        LOGGER.i(0, ss.str());
    }
    LOGGER.i(0, "Correlation computation completed.");

    return ldsc_intercept;
}

void collect_snp_instru(std::stringstream& ss, std::map<std::string, int>& snp_instru_map, int expo_indx, int outcome_indx, std::vector<std::string> snp_instru) {
    int i = 0, nsnp_instru = snp_instru.size();

    ss << expo_indx << " " << outcome_indx << std::endl;
    // With HEIDI-outlier test
    if (nsnp_instru == 0) {
        ss << "NA";
    } else {
        ss << snp_instru[0];
        for (i = 1; i < nsnp_instru; i++)
            ss << " " << snp_instru[i];
    }
    ss << std::endl;
    // Save the SNP instruments
    for (i = 0; i < nsnp_instru; i++)
        snp_instru_map.insert(std::pair<std::string, int>(snp_instru[i], i));
}

void collect_gsmr_trait(std::stringstream& ss, std::vector<std::string> pheno_str, int nexpo, int noutcome) {
    int i = 0;

    ss << "#trait_begin" << std::endl;
    // Exposure
    ss << pheno_str[0];
    for (i = 1; i < nexpo; i++)
        ss << " " << pheno_str[i];
    ss << std::endl;
    // Outcome
    ss << pheno_str[nexpo];
    for (i = 1; i < noutcome; i++)
        ss << " " << pheno_str[i + nexpo];
    ss << std::endl;
    ss << "#trait_end" << std::endl;
}

void collect_gsmr_result(std::stringstream& ss, std::vector<std::vector<double>> bxy_est, int gsmr_alg_flag, std::vector<std::string> pheno_name, int expo_num_buf, int outcome_num_buf, int gsmr_beta_version, int n_gsmr_rst_item) {
    bool output_forward = false, output_reverse = false;
    int i = 0, j = 0, k = 0, pair_index = 0;

    switch (gsmr_alg_flag) {
    case 0:
        output_forward = true;
        break;
    case 1:
        output_reverse = true;
        break;
    case 2:
        output_forward = true;
        output_reverse = true;
        break;
    }

    if (gsmr_beta_version) {
        ss << "Exposure\tOutcome\tbxy\tse\tp\tnsnp\tmulti_snp_based_heidi_outlier" << std::endl;
    } else {
        ss << "Exposure\tOutcome\tbxy\tse\tp\tnsnp" << std::endl;
    }

    k = 0;
    if (output_forward) {
        for (i = 0; i < expo_num_buf; i++) {
            for (j = 0; j < outcome_num_buf; j++, k++) {
                ss << pheno_name[i] << "\t" << pheno_name[expo_num_buf + j];
                for (pair_index = 0; pair_index < n_gsmr_rst_item; pair_index++)
                    ss << '\t' << bxy_est[pair_index][k];
                ss << std::endl;
            }
        }
    }
    if (output_reverse) {
        for (i = 0; i < outcome_num_buf; i++) {
            for (j = 0; j < expo_num_buf; j++, k++) {
                ss << pheno_name[expo_num_buf + i] << "\t" << pheno_name[j];
                for (pair_index = 0; pair_index < n_gsmr_rst_item; pair_index++)
                    ss << "\t" << bxy_est[pair_index][k];
                ss << std::endl;
            }
        }
    }
}

void collect_snp_instru_effect(std::stringstream& ss, std::vector<std::vector<bool>> snp_flag, std::map<std::string, int> snp_instru_map, std::map<std::string, int> meta_snp_map, std::vector<std::string> snp_a1, std::vector<std::string> snp_a2, EigenVector snp_freq, EigenMatrix snp_b, EigenMatrix snp_se) {
    std::map<std::string, int>::iterator iter1, iter2;
    int i = 0, snpindx = 0, npheno = snp_b.cols();
    std::string snpbuf = "";

    ss << "#effect_begin" << std::endl;
    for (iter1 = snp_instru_map.begin(); iter1 != snp_instru_map.end(); iter1++) {
        snpbuf = iter1->first;
        iter2 = meta_snp_map.find(snpbuf);
        if (iter2 == meta_snp_map.end()) continue;
        snpindx = iter2->second;
        ss << snpbuf << " " << snp_a1[snpindx] << " " << snp_a2[snpindx] << " " << snp_freq(snpindx);
        for (i = 0; i < npheno; i++) {
            if (snp_flag[i][snpindx]) ss << " " << snp_b(snpindx, i) << " " << snp_se(snpindx, i);
            else ss << " nan nan";
        }
        ss << std::endl;
    }
    ss << "#effect_end" << std::endl;
}

void MRAnalysis::gsmr(int gsmr_alg_flag, std::string ref_ld_dirt, std::string w_ld_dirt, double freq_thresh, double gwas_thresh, double clump_wind_size, double clump_r2_thresh, double std_heidi_thresh, double global_heidi_thresh, double ld_fdr_thresh, int nsnp_gsmr, bool o_snp_instru_flag, int gsmr_so_alg, int gsmr_beta_version) {
    if (gsmr_beta_version) {
        n_gsmr_rst_item_ = 5;
        gsmr_beta_version_ = 1;
    } else {
        n_gsmr_rst_item_ = 4;
        gsmr_beta_version_ = 0;
    }

    std::vector<std::vector<double>> bxy_est;
    std::map<std::string, int> snp_instru_map;
    std::vector<std::string> afsnps;
    std::stringstream ss, ss_gsmr, ss_pleio;
    ss << "#marker_begin" << std::endl;
    int ntrait = expo_num_ + outcome_num_;

    // Calculate allele frequency
    if (mu_.empty()) calcu_mu();
    LOGGER.i(0, "Checking allele frequencies among the GWAS summary data and the reference sample...");
    afsnps = remove_freq_diff_snps(meta_snp_name_, meta_remain_snp_, snp_name_map_, mu_, meta_snp_freq_, snp_val_flag_, ntrait, freq_thresh, out_);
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

    // Only keep the AF for the target trait. The row count must stay unchanged because
    // meta_snp_name_map_ still uses the original positions of the un-compacted SNP arrays.
    meta_snp_freq_.conservativeResize(Eigen::NoChange, 1);

    // Estimate intercept from LDSC regression
    r_pheno_sample_ = rho_sample_overlap(snp_val_flag_, meta_snp_b_, meta_snp_se_, meta_snp_pval_, meta_snp_n_o_, expo_num_, outcome_num_,
                                         meta_snp_name_, meta_remain_snp_, ref_ld_dirt, w_ld_dirt, gwas_trait_name_, gsmr_so_alg);

    // GSMR analysis
    switch (gsmr_alg_flag) {
    case 0: {
        bxy_est = forward_gsmr(ss, snp_instru_map, gwas_thresh, clump_wind_size, clump_r2_thresh, std_heidi_thresh, global_heidi_thresh, ld_fdr_thresh, nsnp_gsmr, ss_pleio);
        break;
    }
    case 1: {
        bxy_est = reverse_gsmr(ss, snp_instru_map, gwas_thresh, clump_wind_size, clump_r2_thresh, std_heidi_thresh, global_heidi_thresh, ld_fdr_thresh, nsnp_gsmr, ss_pleio);
        break;
    }
    case 2: {
        std::vector<std::vector<double>> bxy_est_buf;
        bxy_est = forward_gsmr(ss, snp_instru_map, gwas_thresh, clump_wind_size, clump_r2_thresh, std_heidi_thresh, global_heidi_thresh, ld_fdr_thresh, nsnp_gsmr, ss_pleio);
        bxy_est_buf = reverse_gsmr(ss, snp_instru_map, gwas_thresh, clump_wind_size, clump_r2_thresh, std_heidi_thresh, global_heidi_thresh, ld_fdr_thresh, nsnp_gsmr, ss_pleio);
        int i = 0;
        for (i = 0; i < n_gsmr_rst_item_; i++) bxy_est[i].insert(bxy_est[i].end(), bxy_est_buf[i].begin(), bxy_est_buf[i].end());
        break;
    }
    }
    ss << "#marker_end" << std::endl;
    LOGGER.i(0, "");

    // Save pleiotropic SNPs
    bool pleio_flag = ss_pleio.str().size() > 0 ? true : false;
    if (pleio_flag) {
        std::string pleio_snpfile = out_ + ".pleio_snps";
        std::ofstream o_pleio_snp(pleio_snpfile.c_str());
        if (!o_pleio_snp) LOGGER.e(0, "cannot open file [" + pleio_snpfile + "] to write pleiotropic SNPs.");
        o_pleio_snp << ss_pleio.str();
        o_pleio_snp.close();
        LOGGER.i(0, "The pleiotropic SNPs filtered by HEIDI-outlier analysis have been saved in [" + pleio_snpfile + "].");
    }

    // Output GSMR result
    collect_gsmr_result(ss_gsmr, bxy_est, gsmr_alg_flag, gwas_trait_name_, expo_num_, outcome_num_, gsmr_beta_version_, n_gsmr_rst_item_);
    // Output the SNP instruments
    if (o_snp_instru_flag) {
        int nsnp_instru = snp_instru_map.size();
        if (nsnp_instru >= nsnp_gsmr) {
            std::stringstream ss_effect, ss_pheno;
            collect_gsmr_trait(ss_pheno, gwas_trait_name_, expo_num_, outcome_num_);
            collect_snp_instru_effect(ss_effect, snp_val_flag_, snp_instru_map, meta_snp_name_map_, meta_snp_a1_, meta_snp_a2_, meta_snp_freq_, meta_snp_b_, meta_snp_se_);
            std::string output_filename = out_ + ".eff_plot.gz";
            LOGGER.i(0, "Saving the SNP instruments for the GSMR plots to [" + output_filename + "] ...");
            gzofstream zofile(output_filename.c_str());
            if (!zofile) LOGGER.e(0, "cannot open the file [" + output_filename + "] to write.");
            zofile << ss_pheno.str() << "#gsmr_begin" << std::endl
                   << ss_gsmr.str()
                   << "#gsmr_end" << std::endl
                   << ss_effect.str() << ss.str();
            zofile.close();
        } else {
            LOGGER.w(0, "Not enough SNP instruments to be saved in the compressed text file.");
        }
    }

    // Output GSMR results
    std::string output_filename = out_ + ".gsmr";
    LOGGER.i(0, "Saving the GSMR analyses results of " + std::to_string(expo_num_) + " exposure(s) and " + std::to_string(outcome_num_) + " outcome(s) to [" + output_filename + "] ...");
    std::ofstream ofile(output_filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + output_filename + "] to write.");
    ofile << ss_gsmr.str();
    ofile.close();
    LOGGER.i(0, "\nGSMR analyses completed.");
}

std::vector<std::vector<double>> MRAnalysis::forward_gsmr(std::stringstream& ss, std::map<std::string, int>& snp_instru_map, double gwas_thresh, double clump_wind_size, double clump_r2_thresh, double std_heidi_thresh, double global_heidi_thresh, double ld_fdr_thresh, int nsnp_gsmr, std::stringstream& ss_pleio) {
    int i = 0, j = 0, k = 0, pair_index = 0, trait_pair_count = expo_num_ * outcome_num_, nsnp = meta_remain_snp_.size();
    std::vector<bool> snp_pair_flag(nsnp);
    std::vector<std::vector<double>> bxy_est;

    bxy_est.resize(n_gsmr_rst_item_);
    for (i = 0; i < n_gsmr_rst_item_; i++) bxy_est[i].resize(trait_pair_count);

    // GSMR analysis
    std::vector<double> gsmr_rst(n_gsmr_rst_item_);
    for (i = 0, pair_index = 0; i < expo_num_; i++) {
        for (j = 0; j < outcome_num_; j++, pair_index++) {
            std::string err_msg = "";
            std::string pleio_snps = "";
            std::vector<std::string> snp_instru;
            for (k = 0; k < nsnp; k++) snp_pair_flag[k] = snp_val_flag_[i][meta_remain_snp_[k]] && snp_val_flag_[j + expo_num_][meta_remain_snp_[k]];
            LOGGER.i(0, "\nForward GSMR analysis for exposure #" + std::to_string(i + 1) + " and outcome #" + std::to_string(j + 1) + " ...");
            gsmr_rst = gsmr_meta(snp_instru, meta_snp_b_.col(i), meta_snp_se_.col(i), meta_snp_pval_.col(i),
                                 meta_snp_b_.col(j + expo_num_), meta_snp_se_.col(j + expo_num_), meta_snp_pval_.col(j + expo_num_), r_pheno_sample_(i, j), snp_pair_flag, gwas_thresh, clump_wind_size, clump_r2_thresh, std_heidi_thresh, global_heidi_thresh, ld_fdr_thresh, nsnp_gsmr, pleio_snps, err_msg);
            if (std::isnan(gsmr_rst[3]))
                LOGGER.w(0, err_msg);
            else
                LOGGER.i(0, "Forward GSMR analysis for exposure #" + std::to_string(i + 1) + " and outcome #" + std::to_string(j + 1) + " completed.");
            for (k = 0; k < n_gsmr_rst_item_; k++) bxy_est[k][pair_index] = gsmr_rst[k];
            // Saving pleiotropic SNPs
            if (pleio_snps.size() > 0) {
                ss_pleio << gwas_trait_name_[i] << " " << gwas_trait_name_[j + expo_num_] << " " << pleio_snps << std::endl;
            }
            // Saving the SNP instruments
            collect_snp_instru(ss, snp_instru_map, i + 1, j + expo_num_ + 1, snp_instru);
        }
    }

    return bxy_est;
}

std::vector<std::vector<double>> MRAnalysis::reverse_gsmr(std::stringstream& ss, std::map<std::string, int>& snp_instru_map, double gwas_thresh, double clump_wind_size, double clump_r2_thresh, double std_heidi_thresh, double global_heidi_thresh, double ld_fdr_thresh, int nsnp_gsmr, std::stringstream& ss_pleio) {
    int i = 0, j = 0, k = 0, pair_index = 0, trait_pair_count = expo_num_ * outcome_num_, nsnp = meta_remain_snp_.size();
    std::vector<bool> snp_pair_flag(nsnp);
    std::vector<std::vector<double>> bxy_est;

    bxy_est.resize(n_gsmr_rst_item_);
    for (i = 0; i < n_gsmr_rst_item_; i++) bxy_est[i].resize(trait_pair_count);

    // GSMR analysis
    std::vector<double> gsmr_rst(n_gsmr_rst_item_);
    for (i = 0, pair_index = 0; i < outcome_num_; i++) {
        for (j = 0; j < expo_num_; j++, pair_index++) {
            std::string err_msg = "";
            std::string pleio_snps = "";
            std::vector<std::string> snp_instru;
            for (k = 0; k < nsnp; k++) snp_pair_flag[k] = snp_val_flag_[i + expo_num_][meta_remain_snp_[k]] && snp_val_flag_[j][meta_remain_snp_[k]];
            LOGGER.i(0, "\nReverse GSMR analysis for exposure #" + std::to_string(j + 1) + " and outcome #" + std::to_string(i + 1) + " ...");
            gsmr_rst = gsmr_meta(snp_instru, meta_snp_b_.col(i + expo_num_), meta_snp_se_.col(i + expo_num_), meta_snp_pval_.col(i + expo_num_),
                                 meta_snp_b_.col(j), meta_snp_se_.col(j), meta_snp_pval_.col(j), r_pheno_sample_(j, i), snp_pair_flag, gwas_thresh, clump_wind_size, clump_r2_thresh, std_heidi_thresh, global_heidi_thresh, ld_fdr_thresh, nsnp_gsmr, pleio_snps, err_msg);
            if (std::isnan(gsmr_rst[3]))
                LOGGER.w(0, err_msg);
            else
                LOGGER.i(0, "Reverse GSMR analysis for exposure #" + std::to_string(j + 1) + " and outcome #" + std::to_string(i + 1) + " completed.");
            for (k = 0; k < n_gsmr_rst_item_; k++) bxy_est[k][pair_index] = gsmr_rst[k];
            // Saving pleiotropic SNPs
            if (pleio_snps.size() > 0) {
                ss_pleio << gwas_trait_name_[i + expo_num_] << " " << gwas_trait_name_[j] << " " << pleio_snps << std::endl;
            }
            // Saving the SNP instruments
            collect_snp_instru(ss, snp_instru_map, i + expo_num_ + 1, j + 1, snp_instru);
        }
    }

    return bxy_est;
}

static MROptions gsmr_options;

int GSMR::register_option(std::map<std::string, std::vector<std::string>>& options_in) {
    auto iter = options_in.find("--gsmr-file");
    if (iter == options_in.end()) return 0;
    std::vector<std::string> files = iter->second;
    options_in.erase(iter);
    if (files.size() != 2) LOGGER.e(0, "--gsmr-file, please specify the GWAS summary data for the exposure(s) and the outcome(s).");
    gsmr_options = consume_common_mr_options(options_in);
    gsmr_options.exposure_list_ = files[0];
    gsmr_options.outcome_list_ = files[1];
    return 1;
}

void GSMR::process_main() {
    GSMR analysis(gsmr_options.out_);
    analysis.read_gsmrfile(
        gsmr_options.exposure_list_,
        gsmr_options.outcome_list_,
        gsmr_options.gwas_thresh_,
        gsmr_options.nsnp_gsmr_,
        gsmr_options.gsmr_so_alg_);
    analysis.gsmr(
        gsmr_options.gsmr_direction_,
        gsmr_options.ref_ld_dir_,
        gsmr_options.w_ld_dir_,
        gsmr_options.freq_thresh_,
        gsmr_options.gwas_thresh_,
        gsmr_options.clump_wind_size_,
        gsmr_options.clump_r2_thresh_,
        gsmr_options.std_heidi_thresh_,
        gsmr_options.global_heidi_thresh_,
        gsmr_options.ld_fdr_thresh_,
        gsmr_options.nsnp_gsmr_,
        gsmr_options.effect_plot_,
        gsmr_options.gsmr_so_alg_,
        gsmr_options.gsmr_beta_version_);
}
