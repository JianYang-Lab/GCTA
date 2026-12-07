#include "analysis/pca/PCAdjustWorkflow.h"

#include "analysis/pca/PCAdjust.h"

#include "data/individual/GenotypeData.h"

#include "data/summary/SummaryData.h"
#include "data/summary/SummaryFile.h"

#include "infra/Logger.h"
#include "infra/GzipInputStream.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace {

std::vector<std::string> read_snp_metafile_txt(std::string metafile, std::map<std::string, int>& gws_snp_name_map, double thresh) {
    std::ifstream meta_snp(metafile.c_str());
    if (!meta_snp)
        LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    std::vector<std::string> snplist = summary_file::read_snp_list_txt(meta_snp, metafile, gws_snp_name_map, thresh);
    meta_snp.close();
    return snplist;
}

std::vector<std::string> read_snp_metafile_gz(std::string metafile, std::map<std::string, int>& gws_snp_name_map, double thresh) {
    GzipInputStream meta_snp(metafile.c_str());
    if (!meta_snp)
        LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    std::vector<std::string> snplist = summary_file::read_snp_list_gz(meta_snp, metafile, gws_snp_name_map, thresh);
    meta_snp.close();
    return snplist;
}

double read_single_metafile_txt(std::string metafile, std::map<std::string, int> id_map,
                                std::vector<std::string>& snp_a1, std::vector<std::string>& snp_a2,
                                EigenVector& snp_freq, EigenVector& snp_b,
                                EigenVector& snp_se, EigenVector& snp_pval,
                                EigenVector& snp_n, std::vector<bool>& snp_flag) {
    std::ifstream meta_raw(metafile.c_str());
    if (!meta_raw)
        LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    const double median_vp = summary_file::read_single_trait_txt(meta_raw, metafile, id_map,
                                                                 snp_a1, snp_a2, snp_freq, snp_b,
                                                                 snp_se, snp_pval, snp_n, snp_flag);
    meta_raw.close();
    return median_vp;
}

double read_single_metafile_gz(std::string metafile, std::map<std::string, int> id_map,
                               std::vector<std::string>& snp_a1, std::vector<std::string>& snp_a2,
                               EigenVector& snp_freq, EigenVector& snp_b,
                               EigenVector& snp_se, EigenVector& snp_pval,
                               EigenVector& snp_n, std::vector<bool>& snp_flag) {
    GzipInputStream meta_raw(metafile.c_str());
    if (!meta_raw)
        LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    const double median_vp = summary_file::read_single_trait_gz(meta_raw, metafile, id_map,
                                                                snp_a1, snp_a2, snp_freq, snp_b,
                                                                snp_se, snp_pval, snp_n, snp_flag);
    meta_raw.close();
    return median_vp;
}

std::vector<std::string> update_snp_freq(std::vector<std::string> meta_snp_name, std::vector<int> meta_snp_remain, std::map<std::string, int> snp_name_map, std::vector<double> ref_freq, EigenMatrix meta_freq, std::vector<std::vector<bool>> snp_flag, int npheno, std::string outfile_name) {
    int i = 0, nsnp = meta_snp_remain.size();
    std::vector<std::string> afsnps = pc_adjust::update_snp_freq(meta_snp_name, meta_snp_remain, snp_name_map, ref_freq, meta_freq, snp_flag, npheno);

    if (!afsnps.empty()) {
        std::string afsnpfile = outfile_name + ".miss_freq.badsnps", strbuf = "";
        std::ofstream oafsnp(afsnpfile.c_str());
        if (!oafsnp) LOGGER.e(0, "cannot open file [" + afsnpfile + "] to write bad SNPs.");
        int nafsnps = afsnps.size();
        for (i = 0; i < nafsnps; i++) oafsnp << afsnps[i] << std::endl;
        oafsnp.close();
        LOGGER.i(0, std::to_string(nafsnps) + " SNP(s) do not have allele frequency information. These SNPs have been saved in [" + afsnpfile + "].");
        if (nafsnps > nsnp * 0.05)
            LOGGER.e(0, "there are too many SNPs without allele frequencies. Please check the GWAS summary data.");
    }
    return (afsnps);
}

void output_snp_effect_for_pc(std::string output_file, std::vector<std::string> meta_snp_name, std::vector<int> meta_snp_remain,
                              std::map<std::string, int> snp_name_map, const std::vector<int>& include,
                              std::vector<std::string> snp_name, std::vector<std::string> snp_a1, std::vector<std::string> snp_a2,
                              EigenVector snp_freq, EigenVector snp_b, EigenVector snp_se, EigenVector snp_pval, EigenVector snp_n,
                              EigenVector snp_b_adj, EigenVector bzx_hat) {
    int i = 0, meta_nsnp = meta_snp_remain.size();

    output_file = output_file + ".pcadj.cma";
    std::ofstream ofile(output_file.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + output_file + "] to write.");

    std::vector<pc_adjust::AdjustedRecord> records;
    for (i = 0; i < meta_nsnp; i++) {
        std::string snpbuf = meta_snp_name[meta_snp_remain[i]];
        auto iter = snp_name_map.find(snpbuf);
        if (iter == snp_name_map.end()) continue;
        int snp_index = iter->second;
        // The effect vectors are restricted to the reference SNPs in include order.
        auto include_position = std::find(include.begin(), include.end(), snp_index);
        if (include_position == include.end()) continue;
        int reference_index = include_position - include.begin();
        records.push_back({snp_name[snp_index], snp_a1[meta_snp_remain[i]], snp_a2[meta_snp_remain[i]],
                           snp_freq(reference_index), snp_b(reference_index), snp_se(reference_index), snp_pval(meta_snp_remain[i]),
                           snp_n(reference_index), snp_b_adj(reference_index), bzx_hat(reference_index)});
    }
    pc_adjust::write_adjusted(ofile, records);
    ofile.close();
}

} // namespace

PCAdjustWorkflow::PCAdjustWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void PCAdjustWorkflow::read_pc_adjust_file() {

    int ncovar = 0, i = 0, j = 0;
    std::vector<std::string> pheno_file, snplist;
    std::string eigenvalue_file = options_.pc_file_ + ".eigenval";
    std::map<std::string, int>::iterator iter;

    // Read the summary data
    LOGGER.i(0, "\nReading eigenvalues from [" + eigenvalue_file + "]...");
    // Read eigenvalue
    std::ifstream in_lambda(eigenvalue_file.c_str());
    if (!in_lambda) LOGGER.e(0, "cannot open the file [" + eigenvalue_file + "] to read.");
    pc_adjust::read_first_column(
        in_lambda,
        [&eigenvalue_file](int line_number) {
            LOGGER.w(0, "Only the first element would be accepted. File [" + eigenvalue_file + "], line " + std::to_string(line_number) + ".");
        },
        [this](const std::string& token) {
            eigen_value_.push_back(atof(token.c_str()));
        });
    in_lambda.close();

    // Read the file list for PC adjust analysis
    std::ifstream meta_list(options_.list_file_.c_str());
    if (!meta_list) LOGGER.e(0, "cannot open the file [" + options_.list_file_ + "] to read.");
    pc_adjust::read_first_column(
        meta_list,
        [this](int line_number) {
            LOGGER.w(0, "Only the first element would be accepted. File [" + options_.list_file_ + "], line " + std::to_string(line_number) + ".");
        },
        [&pheno_file](const std::string& token) {
            pheno_file.push_back(token);
        });
    meta_list.close();

    // Read the SNPs to know the total number of markers
    std::map<std::string, int> gws_snp_name_map;
    ncovar = pheno_file.size() - 1;
    if (ncovar == 0)
        LOGGER.e(0, "At least 1 PC loading vector is required.");
    const int num_eigen_values = static_cast<int>(eigen_value_.size());
    if (ncovar > num_eigen_values)
        LOGGER.e(0, "there are summary data for " + std::to_string(ncovar) + " covariates, but " + std::to_string(eigen_value_.size()) + " eigenvalues are provided.");

    // Covariates
    for (i = 1; i <= ncovar; i++) {
        if (pheno_file[i].substr(pheno_file[i].length() - 3, 3) != ".gz")
            snplist = read_snp_metafile_txt(pheno_file[i], gws_snp_name_map, -9);
        else
            snplist = read_snp_metafile_gz(pheno_file[i], gws_snp_name_map, -9);
        if (i == 1) summary_file::init_meta_snp_map(snplist, meta_snp_name_map_, meta_snp_name_, meta_remain_snp_);
        else update_id_map_kp(snplist, meta_snp_name_map_, meta_remain_snp_);
        update_id_map_kp(snplist, snp_name_map_, include_);
    }
    ttl_mk_num_ = meta_snp_name_map_.size();

    // Target trait
    if (pheno_file[0].substr(pheno_file[0].length() - 3, 3) != ".gz")
        snplist = read_snp_metafile_txt(pheno_file[0], gws_snp_name_map, -9);
    else
        snplist = read_snp_metafile_gz(pheno_file[0], gws_snp_name_map, -9);
    update_id_map_kp(snplist, meta_snp_name_map_, meta_remain_snp_);
    update_id_map_kp(snplist, snp_name_map_, include_);

    // Initialization of variables
    int nsnp = meta_snp_name_map_.size();
    EigenMatrix snp_freq;
    std::vector<std::vector<std::string>> snp_a1, snp_a2;
    SummaryData::init_gwas_variable(snp_a1, snp_a2, snp_freq, meta_snp_b_, meta_snp_se_, meta_snp_pval_, meta_snp_n_o_, ncovar + 1, nsnp);

    // reset SNP variables
    summary_file::update_meta_snp(meta_snp_name_map_, meta_snp_name_, meta_remain_snp_);
    LOGGER.i(0, std::to_string(nsnp) + " SNPs in common between the summary data and the PC loading(s).");

    snp_val_flag_.clear();
    snp_val_flag_.resize(ncovar + 1);
    for (i = 0; i < ncovar + 1; i++) {
        snp_val_flag_[i].resize(nsnp);
        for (j = 0; j < nsnp; j++) snp_val_flag_[i][j] = false;
    }

    // Read the meta analysis
    meta_vp_trait_.resize(ncovar + 1);
    // Target trait and Covariates
    for (i = 0; i <= ncovar; i++) {
        EigenVector snp_freq_buf(nsnp), snp_b_buf(nsnp), snp_se_buf(nsnp), snp_pval_buf(nsnp), snp_n_buf(nsnp);
        if (pheno_file[i].substr(pheno_file[i].length() - 3, 3) != ".gz")
            meta_vp_trait_(i) = read_single_metafile_txt(pheno_file[i], meta_snp_name_map_, snp_a1[i], snp_a2[i], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, snp_val_flag_[i]);
        else meta_vp_trait_(i) = read_single_metafile_gz(pheno_file[i], meta_snp_name_map_, snp_a1[i], snp_a2[i], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, snp_val_flag_[i]);
        if (meta_vp_trait_(i) < 0) {
            if (i == 0) LOGGER.e(0, "negative phenotypic variance of the target trait.");
            else LOGGER.e(0, "negative phenotypic variance of the covariate #" + std::to_string(i + 1) + ".");
        }
        snp_freq.col(i) = snp_freq_buf;
        meta_snp_b_.col(i) = snp_b_buf;
        meta_snp_se_.col(i) = snp_se_buf;
        meta_snp_pval_.col(i) = snp_pval_buf;
        meta_snp_n_o_.col(i) = snp_n_buf;
    }

    // QC of SNPs
    LOGGER.i(0, "Filtering out SNPs with multiple alleles or missing value ...");

    std::vector<std::string> badsnps;
    badsnps = summary_file::remove_bad_snps<EigenMatrix::Scalar>(meta_snp_name_, meta_remain_snp_, snp_val_flag_, snp_a1, snp_a2, snp_freq, meta_snp_b_, meta_snp_se_, meta_snp_pval_, meta_snp_n_o_,
                                                                 snp_name_map_, allele1_, allele2_, 1, ncovar, out_);
    if (badsnps.size() > 0) {
        update_id_map_rm(badsnps, snp_name_map_, include_);
        summary_file::update_mtcojo_snp_rm(badsnps, meta_snp_name_map_, meta_remain_snp_);
    }

    // For output
    meta_snp_a1_ = snp_a1[0];
    meta_snp_a2_ = snp_a2[0];
    meta_snp_freq_ = snp_freq;

    if (nsnp < 1) LOGGER.e(0, "no SNP is retained after filtering.");
    else LOGGER.i(0, std::to_string(nsnp) + " SNPs are retained after filtering.");
    LOGGER.i(0, std::to_string(include_.size()) + " SNPs are in common between the summary data and the LD reference sample.");
}

void PCAdjustWorkflow::adjust_snp_effect_for_pc(EigenVector& bzy_adj, EigenVector& bzx_hat, EigenVector bzy, EigenVector bxy_hat, int wind_size) {
    pc_adjust::Input input{include_, chr_, bp_, meta_snp_b_, meta_snp_n_o_, eigen_value_,
                           static_cast<int>(keep_.size()), wind_size};
    const std::function<void(int, Eigen::VectorXd&)> read_genotype =
        [this](int marker, Eigen::VectorXd& values) {
            makex_eigen_vector(marker, values, false, true);
        };
    pc_adjust::adjust(input, read_genotype, bzy, bxy_hat, bzy_adj, bzx_hat);
}

void PCAdjustWorkflow::run() {

    // Read the summary data
    read_pc_adjust_file();

    int i = 0, j = 0, npheno = meta_snp_b_.cols();

    // Calculate allele frequency
    if (mu_.empty()) calcu_mu();

    // Check allele frequency
    std::vector<std::string> afsnps;
    LOGGER.i(0, "Checking differences in allele frequencies between the GWAS summary data and the reference sample...");
    afsnps = summary_file::remove_freq_diff_snps<EigenMatrix::Scalar>(meta_snp_name_, meta_remain_snp_, snp_name_map_, mu_, meta_snp_freq_, snp_val_flag_, npheno, options_.frequency_threshold_, out_);
    // Update SNPs set
    if (afsnps.size() > 0) {
        update_id_map_rm(afsnps, snp_name_map_, include_);
        summary_file::update_mtcojo_snp_rm(afsnps, meta_snp_name_map_, meta_remain_snp_);
    }
    // Check missing allele frequency
    LOGGER.i(0, "Update allele frequencies for the GWAS summary data ...");
    afsnps = update_snp_freq(meta_snp_name_, meta_remain_snp_, snp_name_map_, mu_, meta_snp_freq_, snp_val_flag_, npheno, out_);
    // Update SNPs set
    if (afsnps.size() > 0) {
        update_id_map_rm(afsnps, snp_name_map_, include_);
        summary_file::update_mtcojo_snp_rm(afsnps, meta_snp_name_map_, meta_remain_snp_);
    }

    // Re-estimate sample sizes
    EigenVector n_o(npheno);
    for (i = 0; i < npheno; i++) {
        EigenVector snp_n = meta_snp_n_o_.col(i);
        n_o(i) = pc_adjust::estimate_sample_size(meta_remain_snp_, meta_snp_freq_.col(i), meta_snp_b_.col(i), meta_snp_se_.col(i), snp_n, meta_vp_trait_(i));
        meta_snp_n_o_.col(i) = snp_n;
    }

    // bxy (PC -> phenotype)
    EigenVector bxy_hat(npheno - 1);
    for (i = 1; i < npheno; i++) {
        EigenVector bzx_tmp = meta_snp_b_.col(i);
        bxy_hat(i - 1) = pc_adjust::estimate_pc_effect(meta_remain_snp_, meta_snp_b_.col(0), meta_snp_freq_.col(0), bzx_tmp, meta_snp_freq_.col(i), meta_snp_n_o_.col(i), n_o(i), ttl_mk_num_, eigen_value_[i - 1]);
        meta_snp_b_.col(i) = bzx_tmp;
        LOGGER << "PC" << i << ", bxy = " << bxy_hat(i - 1) << std::endl;
    }

    // Restrict effects to SNPs in the reference sample
    EigenVector bzy, bzy_se, bzy_pval, bzy_n;
    pc_adjust::restrict_effects(meta_snp_name_map_, snp_name_, include_, meta_snp_freq_, meta_snp_b_, meta_snp_se_, meta_snp_n_o_,
                                bzy, bzy_se, bzy_n, npheno - 1);

    // Estimate delta
    int num_snp = include_.size();
    EigenVector bzy_adj(num_snp);
    EigenVector bzx_hat(num_snp);
    bzy_adj.setZero(num_snp);
    int wind_size = options_.window_size_;
    wind_size = wind_size * 1000;

    adjust_snp_effect_for_pc(bzy_adj, bzx_hat, bzy, bxy_hat, wind_size);

    output_snp_effect_for_pc(out_, meta_snp_name_, meta_remain_snp_, snp_name_map_, include_, snp_name_, meta_snp_a1_, meta_snp_a2_,
                             meta_snp_freq_.col(0), bzy, bzy_se, meta_snp_pval_.col(0), bzy_n, bzy_adj, bzx_hat);
}
