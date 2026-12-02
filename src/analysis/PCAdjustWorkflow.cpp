#include "analysis/PCAdjustWorkflow.h"

#include "analysis/PCAdjust.h"

#include "data/GenotypeData.h"
#include "data/io/SummaryFile.h"
#include "data/summary/SummaryData.h"

#include "infra/Logger.h"
#include "infra/io/zfstream.h"

#include <Eigen/Dense>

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

    std::vector<std::string> snplist = SummaryFile::readSnpListTxt(meta_snp, metafile, gws_snp_name_map, thresh);
    meta_snp.close();
    return snplist;
}

std::vector<std::string> read_snp_metafile_gz(std::string metafile, std::map<std::string, int>& gws_snp_name_map, double thresh) {
    gzifstream meta_snp(metafile.c_str());
    if (!meta_snp)
        LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    std::vector<std::string> snplist = SummaryFile::readSnpListGz(meta_snp, metafile, gws_snp_name_map, thresh);
    meta_snp.close();
    return snplist;
}

double read_single_metafile_txt(std::string metafile, std::map<std::string, int> id_map,
                                std::vector<std::string>& snp_a1, std::vector<std::string>& snp_a2,
                                eigenVector& snp_freq, eigenVector& snp_b,
                                eigenVector& snp_se, eigenVector& snp_pval,
                                eigenVector& snp_n, std::vector<bool>& snp_flag) {
    std::ifstream meta_raw(metafile.c_str());
    if (!meta_raw)
        LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    const double median_vp = SummaryFile::readSingleTraitTxt(meta_raw, metafile, id_map,
                                                             snp_a1, snp_a2, snp_freq, snp_b,
                                                             snp_se, snp_pval, snp_n, snp_flag);
    meta_raw.close();
    return median_vp;
}

double read_single_metafile_gz(std::string metafile, std::map<std::string, int> id_map,
                               std::vector<std::string>& snp_a1, std::vector<std::string>& snp_a2,
                               eigenVector& snp_freq, eigenVector& snp_b,
                               eigenVector& snp_se, eigenVector& snp_pval,
                               eigenVector& snp_n, std::vector<bool>& snp_flag) {
    gzifstream meta_raw(metafile.c_str());
    if (!meta_raw)
        LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    const double median_vp = SummaryFile::readSingleTraitGz(meta_raw, metafile, id_map,
                                                            snp_a1, snp_a2, snp_freq, snp_b,
                                                            snp_se, snp_pval, snp_n, snp_flag);
    meta_raw.close();
    return median_vp;
}

std::vector<std::string> update_snp_freq(std::vector<std::string> meta_snp_name, std::vector<int> meta_snp_remain, std::map<std::string, int> snp_name_map, std::vector<double> ref_freq, eigenMatrix meta_freq, std::vector<std::vector<bool>> snp_flag, int npheno, std::string outfile_name) {
    int i = 0, nsnp = meta_snp_remain.size();
    std::vector<std::string> afsnps = PCAdjust::updateSnpFreq(meta_snp_name, meta_snp_remain, snp_name_map, ref_freq, meta_freq, snp_flag, npheno);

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
                              std::map<std::string, int> snp_name_map, std::vector<std::string> snp_name, std::vector<std::string> snp_a1, std::vector<std::string> snp_a2,
                              eigenVector snp_freq, eigenVector snp_b, eigenVector snp_se, eigenVector snp_pval, eigenVector snp_n,
                              eigenVector snp_b_adj, eigenVector bzx_hat) {
    int i = 0, meta_nsnp = meta_snp_remain.size();

    output_file = output_file + ".pcadj.cma";
    std::ofstream ofile(output_file.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + output_file + "] to write.");

    std::vector<PCAdjust::AdjustedRecord> records;
    for (i = 0; i < meta_nsnp; i++) {
        std::string snpbuf = meta_snp_name[meta_snp_remain[i]];
        std::map<std::string, int>::iterator iter = snp_name_map.find(snpbuf);
        if (iter == snp_name_map.end()) continue;
        int i_buf = iter->second;
        records.push_back({snp_name[i_buf], snp_a1[meta_snp_remain[i]], snp_a2[meta_snp_remain[i]],
                           snp_freq(i_buf), snp_b(i_buf), snp_se(i_buf), snp_pval(meta_snp_remain[i]),
                           snp_n(i_buf), snp_b_adj(i_buf), bzx_hat(i_buf)});
    }
    PCAdjust::writeAdjusted(ofile, records);
    ofile.close();
}

} // namespace

PCAdjustWorkflow::PCAdjustWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), _options(std::move(options)) {
}

void PCAdjustWorkflow::read_pc_adjust_file() {

    int ncovar = 0, i = 0, j = 0;
    std::vector<std::string> pheno_file, snplist;
    std::string eigenvalue_file = _options.pcFile + ".eigenval";
    std::map<std::string, int>::iterator iter;

    // Read the summary data
    LOGGER.i(0, "\nReading eigenvalues from [" + eigenvalue_file + "]...");
    // Read eigenvalue
    std::ifstream in_lambda(eigenvalue_file.c_str());
    if (!in_lambda) LOGGER.e(0, "cannot open the file [" + eigenvalue_file + "] to read.");
    PCAdjust::readFirstColumn(
        in_lambda,
        [&eigenvalue_file](int line_number) {
            LOGGER.w(0, "Only the first element would be accepted. File [" + eigenvalue_file + "], line " + std::to_string(line_number) + ".");
        },
        [this](const std::string& token) {
            _eigen_value.push_back(atof(token.c_str()));
        });
    in_lambda.close();

    // Read the file list for PC adjust analysis
    std::ifstream meta_list(_options.listFile.c_str());
    if (!meta_list) LOGGER.e(0, "cannot open the file [" + _options.listFile + "] to read.");
    PCAdjust::readFirstColumn(
        meta_list,
        [this](int line_number) {
            LOGGER.w(0, "Only the first element would be accepted. File [" + _options.listFile + "], line " + std::to_string(line_number) + ".");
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
    if (ncovar > _eigen_value.size())
        LOGGER.e(0, "there are summary data for " + std::to_string(ncovar) + " covariates, but " + std::to_string(_eigen_value.size()) + " eigenvalues are provided.");

    // Covariates
    for (i = 1; i <= ncovar; i++) {
        if (pheno_file[i].substr(pheno_file[i].length() - 3, 3) != ".gz")
            snplist = read_snp_metafile_txt(pheno_file[i], gws_snp_name_map, -9);
        else
            snplist = read_snp_metafile_gz(pheno_file[i], gws_snp_name_map, -9);
        if (i == 1) SummaryFile::initMetaSnpMap(snplist, _meta_snp_name_map, _meta_snp_name, _meta_remain_snp);
        else update_id_map_kp(snplist, _meta_snp_name_map, _meta_remain_snp);
        update_id_map_kp(snplist, _snp_name_map, _include);
    }
    _ttl_mk_num = _meta_snp_name_map.size();

    // Target trait
    if (pheno_file[0].substr(pheno_file[0].length() - 3, 3) != ".gz")
        snplist = read_snp_metafile_txt(pheno_file[0], gws_snp_name_map, -9);
    else
        snplist = read_snp_metafile_gz(pheno_file[0], gws_snp_name_map, -9);
    update_id_map_kp(snplist, _meta_snp_name_map, _meta_remain_snp);
    update_id_map_kp(snplist, _snp_name_map, _include);

    // Initialization of variables
    int nsnp = _meta_snp_name_map.size();
    eigenMatrix snp_freq;
    std::vector<std::vector<std::string>> snp_a1, snp_a2;
    SummaryData::init_gwas_variable(snp_a1, snp_a2, snp_freq, _meta_snp_b, _meta_snp_se, _meta_snp_pval, _meta_snp_n_o, ncovar + 1, nsnp);

    // reset SNP variables
    SummaryFile::updateMetaSnp(_meta_snp_name_map, _meta_snp_name, _meta_remain_snp);
    LOGGER.i(0, std::to_string(nsnp) + " SNPs in common between the summary data and the PC loading(s).");

    _snp_val_flag.clear();
    _snp_val_flag.resize(ncovar + 1);
    for (i = 0; i < ncovar + 1; i++) {
        _snp_val_flag[i].resize(nsnp);
        for (j = 0; j < nsnp; j++) _snp_val_flag[i][j] = false;
    }

    // Read the meta analysis
    _meta_vp_trait.resize(ncovar + 1);
    // Target trait and Covariates
    for (i = 0; i <= ncovar; i++) {
        eigenVector snp_freq_buf(nsnp), snp_b_buf(nsnp), snp_se_buf(nsnp), snp_pval_buf(nsnp), snp_n_buf(nsnp);
        if (pheno_file[i].substr(pheno_file[i].length() - 3, 3) != ".gz")
            _meta_vp_trait(i) = read_single_metafile_txt(pheno_file[i], _meta_snp_name_map, snp_a1[i], snp_a2[i], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, _snp_val_flag[i]);
        else _meta_vp_trait(i) = read_single_metafile_gz(pheno_file[i], _meta_snp_name_map, snp_a1[i], snp_a2[i], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, _snp_val_flag[i]);
        if (_meta_vp_trait(i) < 0) {
            if (i == 0) LOGGER.e(0, "negative phenotypic variance of the target trait.");
            else LOGGER.e(0, "negative phenotypic variance of the covariate #" + std::to_string(i + 1) + ".");
        }
        snp_freq.col(i) = snp_freq_buf;
        _meta_snp_b.col(i) = snp_b_buf;
        _meta_snp_se.col(i) = snp_se_buf;
        _meta_snp_pval.col(i) = snp_pval_buf;
        _meta_snp_n_o.col(i) = snp_n_buf;
    }

    // QC of SNPs
    LOGGER.i(0, "Filtering out SNPs with multiple alleles or missing value ...");

    std::vector<std::string> badsnps;
    badsnps = SummaryFile::removeBadSnps<eigenMatrix::Scalar>(_meta_snp_name, _meta_remain_snp, _snp_val_flag, snp_a1, snp_a2, snp_freq, _meta_snp_b, _meta_snp_se, _meta_snp_pval, _meta_snp_n_o,
                                                              _snp_name_map, _allele1, _allele2, 1, ncovar, _out);
    if (badsnps.size() > 0) {
        update_id_map_rm(badsnps, _snp_name_map, _include);
        SummaryFile::updateMtcojoSnpRm(badsnps, _meta_snp_name_map, _meta_remain_snp);
    }

    // For output
    _meta_snp_a1 = snp_a1[0];
    _meta_snp_a2 = snp_a2[0];
    _meta_snp_freq = snp_freq;

    if (nsnp < 1) LOGGER.e(0, "no SNP is retained after filtering.");
    else LOGGER.i(0, std::to_string(nsnp) + " SNPs are retained after filtering.");
    LOGGER.i(0, std::to_string(_include.size()) + " SNPs are in common between the summary data and the LD reference sample.");
}

void PCAdjustWorkflow::adjust_snp_effect_for_pc(eigenVector& bzy_adj, eigenVector& bzx_hat, eigenVector bzy, eigenVector bxy_hat, int wind_size) {
    PCAdjust::Input input{_include, _chr, _bp, _meta_snp_b, _meta_snp_n_o, _eigen_value,
                          static_cast<int>(_keep.size()), wind_size};
    const std::function<void(int, Eigen::VectorXd&)> readGenotype =
        [this](int marker, Eigen::VectorXd& values) {
            makex_eigenVector(marker, values, false, true);
        };
    PCAdjust::adjust(input, readGenotype, bzy, bxy_hat, bzy_adj, bzx_hat);
}

void PCAdjustWorkflow::run() {

    // Read the summary data
    read_pc_adjust_file();

    int i = 0, j = 0, npheno = _meta_snp_b.cols();

    // Calculate allele frequency
    if (_mu.empty()) calcu_mu();

    // Check allele frequency
    std::vector<std::string> afsnps;
    LOGGER.i(0, "Checking differences in allele frequencies between the GWAS summary data and the reference sample...");
    afsnps = SummaryFile::removeFreqDiffSnps<eigenMatrix::Scalar>(_meta_snp_name, _meta_remain_snp, _snp_name_map, _mu, _meta_snp_freq, _snp_val_flag, npheno, _options.frequencyThreshold, _out);
    // Update SNPs set
    if (afsnps.size() > 0) {
        update_id_map_rm(afsnps, _snp_name_map, _include);
        SummaryFile::updateMtcojoSnpRm(afsnps, _meta_snp_name_map, _meta_remain_snp);
    }
    // Check missing allele frequency
    LOGGER.i(0, "Update allele frequencies for the GWAS summary data ...");
    afsnps = update_snp_freq(_meta_snp_name, _meta_remain_snp, _snp_name_map, _mu, _meta_snp_freq, _snp_val_flag, npheno, _out);
    // Update SNPs set
    if (afsnps.size() > 0) {
        update_id_map_rm(afsnps, _snp_name_map, _include);
        SummaryFile::updateMtcojoSnpRm(afsnps, _meta_snp_name_map, _meta_remain_snp);
    }

    // Re-estimate sample sizes
    eigenVector n_o(npheno);
    for (i = 0; i < npheno; i++) {
        eigenVector snp_n = _meta_snp_n_o.col(i);
        n_o(i) = PCAdjust::estimateSampleSize(_meta_remain_snp, _meta_snp_freq.col(i), _meta_snp_b.col(i), _meta_snp_se.col(i), snp_n, _meta_vp_trait(i));
        _meta_snp_n_o.col(i) = snp_n;
    }

    // bxy (PC -> phenotype)
    eigenVector bxy_hat(npheno - 1);
    for (i = 1; i < npheno; i++) {
        eigenVector bzx_tmp = _meta_snp_b.col(i);
        bxy_hat(i - 1) = PCAdjust::estimatePcEffect(_meta_remain_snp, _meta_snp_b.col(0), _meta_snp_freq.col(0), bzx_tmp, _meta_snp_freq.col(i), _meta_snp_n_o.col(i), n_o(i), _ttl_mk_num, _eigen_value[i - 1]);
        _meta_snp_b.col(i) = bzx_tmp;
        LOGGER << "PC" << i << ", bxy = " << bxy_hat(i - 1) << std::endl;
    }

    // Restrict effects to SNPs in the reference sample
    eigenVector bzy, bzy_se, bzy_pval, bzy_n;
    PCAdjust::restrictEffects(_meta_snp_name_map, _snp_name, _include, _meta_snp_freq, _meta_snp_b, _meta_snp_se, _meta_snp_n_o,
                              bzy, bzy_se, bzy_n, npheno - 1);

    // Estimate delta
    int m = _include.size();
    eigenVector bzy_adj(m);
    eigenVector bzx_hat(m);
    bzy_adj.setZero(m);
    int wind_size = _options.windowSize;
    wind_size = wind_size * 1000;

    adjust_snp_effect_for_pc(bzy_adj, bzx_hat, bzy, bxy_hat, wind_size);

    output_snp_effect_for_pc(_out, _meta_snp_name, _meta_remain_snp, _snp_name_map, _snp_name, _meta_snp_a1, _meta_snp_a2,
                             _meta_snp_freq.col(0), bzy, bzy_se, _meta_snp_pval.col(0), bzy_n, bzy_adj, bzx_hat);
}
