#include "gcta.h"

#include "analysis/PCAdjust.h"

#include "infra/Logger.h"

#include <functional>
#include <iterator>

void gcta::read_pc_adjust_file(string pcadjust_list_file, string pc_file) {

    int ncovar=0, i=0, j=0;
    vector<string> pheno_file, snplist;
    string strbuf = "", eigenvalue_file = pc_file + ".eigenval";
    std::map<string,int>::iterator iter;

    // Read the summary data
    LOGGER.i(0, "\nReading eigenvalues from [" + eigenvalue_file + "]...");
    // Read eigenvalue
    int line_number = 0;
    std::istringstream linebuf;
    ifstream in_lambda(eigenvalue_file.c_str());
    if (!in_lambda) LOGGER.e(0, "cannot open the file [" + eigenvalue_file + "] to read.");
    while(std::getline(in_lambda, strbuf)) {
        line_number++;
        linebuf.clear();
        linebuf.str(strbuf);
        std::istream_iterator<string> begin(linebuf), end;
        vector<string> line_elements(begin, end);
        if(line_elements.size() > 1) {
            LOGGER.w(0, "Only the first element would be accepted. File [" + eigenvalue_file + "], line " + to_string(line_number) + ".");
        }
        _eigen_value.push_back(atof(line_elements[0].c_str()));
    }
    in_lambda.close();
    
    // Read the file list for PC adjust analysis
    line_number = 0;
    ifstream meta_list(pcadjust_list_file.c_str());
    if (!meta_list) LOGGER.e(0, "cannot open the file [" + pcadjust_list_file + "] to read.");
    while(std::getline(meta_list, strbuf)) {
        line_number++;
        linebuf.clear();
        linebuf.str(strbuf);
        std::istream_iterator<string> begin(linebuf), end;
        vector<string> line_elements(begin, end);
        if(line_elements.size() > 1) {
            LOGGER.w(0, "Only the first element would be accepted. File [" + pcadjust_list_file + "], line " + to_string(line_number) + ".");
        }
        pheno_file.push_back(line_elements[0]);
    }
    meta_list.close();

    // Read the SNPs to know the total number of markers
    map<string,int> gws_snp_name_map;
    ncovar = pheno_file.size() - 1;
    if(ncovar == 0)
       LOGGER.e(0, "At least 1 PC loading vector is required.");
    if(ncovar > _eigen_value.size())
        LOGGER.e(0, "there are summary data for " + to_string(ncovar) + " covariates, but " + to_string(_eigen_value.size()) + " eigenvalues are provided.");

    // Covariates
    for( i=1; i<=ncovar; i++) {
        if(pheno_file[i].substr(pheno_file[i].length()-3,3)!=".gz")
            snplist=read_snp_metafile_txt(pheno_file[i], gws_snp_name_map, -9);
        else 
            snplist=read_snp_metafile_gz(pheno_file[i], gws_snp_name_map, -9);
        if( i == 1 ) init_meta_snp_map(snplist, _meta_snp_name_map, _meta_snp_name, _meta_remain_snp);
        else update_id_map_kp(snplist, _meta_snp_name_map, _meta_remain_snp);
        update_id_map_kp(snplist, _snp_name_map, _include);
    }
    _ttl_mk_num = _meta_snp_name_map.size();

    // Target trait
    if(pheno_file[0].substr(pheno_file[0].length()-3,3)!=".gz")
        snplist=read_snp_metafile_txt(pheno_file[0], gws_snp_name_map, -9);
    else 
        snplist=read_snp_metafile_gz(pheno_file[0], gws_snp_name_map, -9);
    update_id_map_kp(snplist, _meta_snp_name_map, _meta_remain_snp);
    update_id_map_kp(snplist, _snp_name_map, _include);

    // Initialization of variables
    int nsnp = _meta_snp_name_map.size();
    eigenMatrix snp_freq;
    vector<vector<string>> snp_a1, snp_a2;
    init_gwas_variable(snp_a1, snp_a2, snp_freq, _meta_snp_b, _meta_snp_se, _meta_snp_pval, _meta_snp_n_o, ncovar+1, nsnp); 

    // reset SNP variables
    update_meta_snp(_meta_snp_name_map, _meta_snp_name, _meta_remain_snp);
    LOGGER.i(0, to_string(nsnp) + " SNPs in common between the summary data and the PC loading(s).");

    _snp_val_flag.clear(); _snp_val_flag.resize(ncovar+1);
    for(i=0; i<ncovar+1; i++) {
        _snp_val_flag[i].resize(nsnp);
        for(j=0; j<nsnp; j++) _snp_val_flag[i][j] = false;
    }
    
    // Read the meta analysis
    _meta_vp_trait.resize(ncovar+1);
    // Target trait and Covariates
    for(i=0; i<=ncovar; i++) {
        eigenVector snp_freq_buf(nsnp), snp_b_buf(nsnp), snp_se_buf(nsnp), snp_pval_buf(nsnp), snp_n_buf(nsnp);
        if(pheno_file[i].substr(pheno_file[i].length()-3,3)!=".gz")
            _meta_vp_trait(i) = read_single_metafile_txt(pheno_file[i], _meta_snp_name_map, snp_a1[i], snp_a2[i], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, _snp_val_flag[i]);
        else _meta_vp_trait(i) = read_single_metafile_gz(pheno_file[i], _meta_snp_name_map, snp_a1[i], snp_a2[i], snp_freq_buf, snp_b_buf, snp_se_buf, snp_pval_buf, snp_n_buf, _snp_val_flag[i]);
        if(_meta_vp_trait(i) < 0) {
            if(i==0) LOGGER.e(0, "negative phenotypic variance of the target trait.");
            else LOGGER.e(0, "negative phenotypic variance of the covariate #" + to_string(i+1) + ".");
        }
        snp_freq.col(i) = snp_freq_buf;
        _meta_snp_b.col(i) = snp_b_buf;
        _meta_snp_se.col(i) = snp_se_buf;
        _meta_snp_pval.col(i) = snp_pval_buf;
        _meta_snp_n_o.col(i) = snp_n_buf;
    }

    // QC of SNPs
    LOGGER.i(0, "Filtering out SNPs with multiple alleles or missing value ...");
    
    vector<string> badsnps;
    badsnps = remove_bad_snps(_meta_snp_name, _meta_remain_snp, _snp_val_flag, snp_a1, snp_a2, snp_freq,  _meta_snp_b, _meta_snp_se, _meta_snp_pval, _meta_snp_n_o, 
                             _snp_name_map, _allele1, _allele2, 1, ncovar, _out);                             
    if(badsnps.size()>0) {
        update_id_map_rm(badsnps, _snp_name_map, _include);
        update_mtcojo_snp_rm(badsnps, _meta_snp_name_map, _meta_remain_snp);
    }

    // For output
    _meta_snp_a1 = snp_a1[0]; _meta_snp_a2 = snp_a2[0];
    _meta_snp_freq = snp_freq;  
   
    if(nsnp<1) LOGGER.e(0, "no SNP is retained after filtering.");
    else LOGGER.i(0, to_string(nsnp) + " SNPs are retained after filtering.");
    LOGGER.i(0, to_string(_include.size()) + " SNPs are in common between the summary data and the LD reference sample.");
}

vector<string> update_snp_freq(vector<string> meta_snp_name, vector<int> meta_snp_remain, map<string,int> snp_name_map, vector<double> ref_freq, eigenMatrix meta_freq, vector<vector<bool>> snp_flag, int npheno, string outfile_name) {
    int i = 0, nsnp = meta_snp_remain.size();
    vector<string> afsnps = PCAdjust::updateSnpFreq(meta_snp_name, meta_snp_remain, snp_name_map, ref_freq, meta_freq, snp_flag, npheno);

    if (!afsnps.empty()) {
        string afsnpfile = outfile_name + ".miss_freq.badsnps", strbuf="";
        ofstream oafsnp(afsnpfile.c_str());
        if(!oafsnp) LOGGER.e(0, "cannot open file [" + afsnpfile + "] to write bad SNPs.");
        int nafsnps = afsnps.size();
        for (i = 0; i < nafsnps; i++) oafsnp << afsnps[i] << endl;
        oafsnp.close();
        LOGGER.i(0,  to_string(nafsnps) + " SNP(s) do not have allele frequency information. These SNPs have been saved in [" + afsnpfile + "].");
        if(nafsnps > nsnp*0.05) 
            LOGGER.e(0, "there are too many SNPs without allele frequencies. Please check the GWAS summary data.");
    }
    return(afsnps);
}

double calcu_ztz_product_b(map<string,int> meta_snp_name_map, vector<string> snp_name, vector<int> snp_remain, 
                           eigenVector snp_delta, eigenVector ztz_vec, double ztz_target, 
                           int snp_target, int snp_wind_start, int snp_wind_end, vector<int> snp_chr, vector<int> snp_bp, 
                           vector<double> lambda, int wind_size, double nsnps, int ncovar) {
    int i = 0, j = 0, snp_test_start = -1, snp_test_end = -1;

    // Start SNP
    for(i=snp_wind_start; i<=snp_wind_end; i++) {
        if(abs(snp_bp[snp_remain[snp_target]] - snp_bp[snp_remain[i]]) >= wind_size) continue;
        snp_test_start = i; break;
    }
    // End SNP
    for(i=snp_wind_end; i>=snp_wind_start; i--) {
        if(abs(snp_bp[snp_remain[snp_target]] - snp_bp[snp_remain[i]]) >= wind_size) continue;
        snp_test_end = i; break;
    }
    
    int nsnp_test = snp_test_end - snp_test_start + 1;
    eigenVector ztz_tmp = ztz_vec.segment(snp_test_start, nsnp_test), delta = snp_delta.segment(snp_test_start, nsnp_test);
    double d_buf = ztz_tmp.dot(delta);
    d_buf /= (ztz_target*(double)nsnps);

    return d_buf;
}

void gcta::adjust_snp_effect_for_pc(eigenVector &bzy_adj, eigenVector &bzx_hat, eigenVector bzy, eigenVector bxy_hat, int wind_size) {
    PCAdjust::Input input{_include, _chr, _bp, _meta_snp_b, _meta_snp_n_o, _eigen_value,
                          static_cast<int>(_keep.size()), wind_size};
    const std::function<void(int, Eigen::VectorXd &)> readGenotype =
        [this](int marker, Eigen::VectorXd &values) {
            makex_eigenVector(marker, values, false, true);
        };
    PCAdjust::adjust(input, readGenotype, bzy, bxy_hat, bzy_adj, bzx_hat);
}

void output_snp_effect_for_pc(string output_file, vector<string> meta_snp_name, vector<int> meta_snp_remain, 
                              map<string,int> snp_name_map, vector<string> snp_name, vector<string> snp_a1, vector<string> snp_a2,
                              eigenVector snp_freq, eigenVector snp_b, eigenVector snp_se, eigenVector snp_pval, eigenVector snp_n, 
                              eigenVector snp_b_adj, eigenVector bzx_hat) {
    int i=0, meta_nsnp = meta_snp_remain.size();
    
    output_file = output_file + ".pcadj.cma";
    ofstream ofile(output_file.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + output_file + "] to write.");

    vector<PCAdjust::AdjustedRecord> records;
    for (i = 0; i < meta_nsnp; i++) {
        string snpbuf = meta_snp_name[meta_snp_remain[i]];
        map<string,int>::iterator iter = snp_name_map.find(snpbuf);
        if(iter==snp_name_map.end()) continue;
        int i_buf = iter->second;
        records.push_back({snp_name[i_buf], snp_a1[meta_snp_remain[i]], snp_a2[meta_snp_remain[i]],
                           snp_freq(i_buf), snp_b(i_buf), snp_se(i_buf), snp_pval(meta_snp_remain[i]),
                           snp_n(i_buf), snp_b_adj(i_buf), bzx_hat(i_buf)});
    }
    PCAdjust::writeAdjusted(ofile, records);
    ofile.close();
}

void gcta::pc_adjust(string pcadjust_list_file, string pc_file, double freq_thresh, int wind_size) {

    // Read the summary data
    read_pc_adjust_file(pcadjust_list_file, pc_file);

    int i = 0, j = 0, npheno = _meta_snp_b.cols();

    // Calculate allele frequency
    if (_mu.empty()) calcu_mu();

    // Check allele frequency
    vector<string> afsnps;
    LOGGER.i(0, "Checking differences in allele frequencies between the GWAS summary data and the reference sample...");
    afsnps = remove_freq_diff_snps(_meta_snp_name, _meta_remain_snp, _snp_name_map, _mu, _meta_snp_freq, _snp_val_flag, npheno, freq_thresh, _out);
    // Update SNPs set
    if( afsnps.size()>0 ) {
        update_id_map_rm(afsnps, _snp_name_map, _include);
        update_mtcojo_snp_rm(afsnps, _meta_snp_name_map, _meta_remain_snp);
    }
    // Check missing allele frequency
    LOGGER.i(0, "Update allele frequencies for the GWAS summary data ...");
    afsnps = update_snp_freq(_meta_snp_name, _meta_remain_snp, _snp_name_map, _mu, _meta_snp_freq, _snp_val_flag, npheno, _out);
    // Update SNPs set
    if( afsnps.size()>0 ) {
        update_id_map_rm(afsnps, _snp_name_map, _include);
        update_mtcojo_snp_rm(afsnps, _meta_snp_name_map, _meta_remain_snp);
    }

    // Re-estimate sample sizes
    eigenVector n_o(npheno);
    for(i=0; i<npheno; i++) {
       eigenVector snp_n = _meta_snp_n_o.col(i);
       n_o(i) = PCAdjust::estimateSampleSize(_meta_remain_snp, _meta_snp_freq.col(i), _meta_snp_b.col(i), _meta_snp_se.col(i), snp_n, _meta_vp_trait(i));
       _meta_snp_n_o.col(i) = snp_n;
    }
    
    // bxy (PC -> phenotype)
    eigenVector bxy_hat(npheno-1);
    for(i=1; i<npheno; i++) {
        eigenVector bzx_tmp = _meta_snp_b.col(i);
        bxy_hat(i-1) = PCAdjust::estimatePcEffect(_meta_remain_snp, _meta_snp_b.col(0), _meta_snp_freq.col(0), bzx_tmp, _meta_snp_freq.col(i), _meta_snp_n_o.col(i), n_o(i), _ttl_mk_num, _eigen_value[i-1]);
        _meta_snp_b.col(i) = bzx_tmp;
        LOGGER << "PC" << i << ", bxy = " << bxy_hat(i-1) << endl;
    }

    // Restrict effects to SNPs in the reference sample
    eigenVector bzy, bzy_se, bzy_pval, bzy_n;
    PCAdjust::restrictEffects(_meta_snp_name_map, _snp_name, _include, _meta_snp_freq, _meta_snp_b, _meta_snp_se, _meta_snp_n_o,
                              bzy, bzy_se, bzy_n, npheno-1);

    // Estimate delta
    int m = _include.size();
    eigenVector bzy_adj(m);
    eigenVector bzx_hat(m);
    bzy_adj.setZero(m);
    wind_size = wind_size*1000;
    
    adjust_snp_effect_for_pc(bzy_adj, bzx_hat, bzy, bxy_hat, wind_size);
    
    output_snp_effect_for_pc(_out, _meta_snp_name, _meta_remain_snp, _snp_name_map, _snp_name, _meta_snp_a1, _meta_snp_a2, 
                             _meta_snp_freq.col(0), bzy, bzy_se, _meta_snp_pval.col(0), bzy_n, bzy_adj, bzx_hat);
}
