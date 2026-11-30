#include "gcta.h"

#include "data/io/SummaryFile.h"

#include "infra/Logger.h"

#include <algorithm>
#include <iterator>

void gcta::init_meta_snp_map(vector<string> snplist, map<string, int> &snp_name_map, vector<string> &snp_name, vector<int> &remain_snp) {
    SummaryFile::initMetaSnpMap(snplist, snp_name_map, snp_name, remain_snp);
}

void gcta::init_gwas_variable(vector<vector<string>> &snp_a1, vector<vector<string>> &snp_a2, eigenMatrix &snp_freq, eigenMatrix &snp_b, eigenMatrix &snp_se, eigenMatrix &snp_pval, eigenMatrix &n, int npheno, int nsnp) {
    int i = 0;
    // two alleles
    snp_a1.clear(); snp_a2.clear();
    snp_a1.resize(npheno); snp_a2.resize(npheno);
    for( i=0; i<npheno; i++) {
        snp_a1[i].resize(nsnp); snp_a2[i].resize(nsnp);
    }
    // allele frequency
    snp_freq.resize(nsnp, npheno);
    // effect size, se, p-value and sample size
    snp_b.resize(nsnp, npheno); snp_se.resize(nsnp, npheno);
    snp_pval.resize(nsnp, npheno); n.resize(nsnp, npheno);
}

void gcta::update_meta_snp(map<string,int> &snp_name_map, vector<string> &snp_name, vector<int> &snp_remain) {
    SummaryFile::updateMetaSnp(snp_name_map, snp_name, snp_remain);
}

void gcta::update_mtcojo_snp_rm(vector<string> adjsnps, map<string,int> &snp_id_map, vector<int> &remain_snp_indx) {
    SummaryFile::updateMtcojoSnpRm(adjsnps, snp_id_map, remain_snp_indx);
}

vector<string> gcta::read_snp_metafile_txt(string metafile, map<string,int> &gws_snp_name_map, double thresh) {
    ifstream meta_snp(metafile.c_str());
    if (!meta_snp)
         LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    vector<string> snplist = SummaryFile::readSnpListTxt(meta_snp, metafile, gws_snp_name_map, thresh);
    meta_snp.close();
    return snplist;
}

vector<string> gcta::read_snp_metafile_gz(string metafile, map<string,int> &gws_snp_name_map, double thresh) {
    gzifstream meta_snp(metafile.c_str());
    if (!meta_snp)
         LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    vector<string> snplist = SummaryFile::readSnpListGz(meta_snp, metafile, gws_snp_name_map, thresh);
    meta_snp.close();
    return snplist;
}

double gcta::read_single_metafile_txt(string metafile, map<string, int> id_map,
                         vector<string> &snp_a1, vector<string> &snp_a2,
                         eigenVector &snp_freq, eigenVector &snp_b,
                         eigenVector &snp_se, eigenVector &snp_pval,
                         eigenVector &snp_n, vector<bool> &snp_flag) {
    ifstream meta_raw(metafile.c_str());
    if (!meta_raw)
        LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    const double median_vp = SummaryFile::readSingleTraitTxt(meta_raw, metafile, id_map,
                                                             snp_a1, snp_a2, snp_freq, snp_b,
                                                             snp_se, snp_pval, snp_n, snp_flag);
    meta_raw.close();
    return median_vp;
}

double gcta::read_single_metafile_gz(string metafile, map<string, int> id_map,
                         vector<string> &snp_a1, vector<string> &snp_a2,
                         eigenVector &snp_freq, eigenVector &snp_b,
                         eigenVector &snp_se, eigenVector &snp_pval,
                         eigenVector &snp_n, vector<bool> &snp_flag) {
    gzifstream meta_raw(metafile.c_str());
    if (!meta_raw)
        LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    const double median_vp = SummaryFile::readSingleTraitGz(meta_raw, metafile, id_map,
                                                            snp_a1, snp_a2, snp_freq, snp_b,
                                                            snp_se, snp_pval, snp_n, snp_flag);
    meta_raw.close();
    return median_vp;
}

vector<string> gcta::remove_bad_snps(vector<string> snp_name, vector<int> snp_remain, vector<vector<bool>> snp_flag, vector<vector<string>> &snp_a1, vector<vector<string>> &snp_a2, eigenMatrix &snp_freq,  
                                    eigenMatrix &snp_b, eigenMatrix snp_se, eigenMatrix snp_pval, eigenMatrix snp_n, map<string,int> plink_snp_name_map, vector<string> snp_ref_a1, vector<string> snp_ref_a2, 
                                    int ntarget, int ncovar, string outfile_name) {
    return SummaryFile::removeBadSnps<eigenMatrix::Scalar>(snp_name, snp_remain, snp_flag,
                                                           snp_a1, snp_a2, snp_freq, snp_b,
                                                           snp_se, snp_pval, snp_n,
                                                           plink_snp_name_map, snp_ref_a1,
                                                           snp_ref_a2, ntarget, ncovar,
                                                           outfile_name);
}

vector<string> gcta::remove_freq_diff_snps(vector<string> meta_snp_name, vector<int> meta_snp_remain, map<string,int> snp_name_map, vector<double> ref_freq, eigenMatrix meta_freq, vector<vector<bool>> snp_flag, int ntrait, double freq_thresh, string outfile_name) {
    return SummaryFile::removeFreqDiffSnps<eigenMatrix::Scalar>(meta_snp_name, meta_snp_remain, snp_name_map, ref_freq, meta_freq, snp_flag, ntrait, freq_thresh, outfile_name);
}
