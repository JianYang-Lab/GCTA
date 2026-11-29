/*
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * Implementations of functions for mixed linera model association analysis
 *
 * 2013 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */

#include "gcta.h"

#include "analysis/MLMA.h"
#include "analysis/MLMALOCO.h"
#include "analysis/REMLSampleLayout.h"

#include <utility>

void gcta::mlma(string grm_file, bool m_grm_flag, string subtract_grm_file, string phen_file, string qcovar_file, string covar_file, int mphen, int MaxIter, vector<double> reml_priors, vector<double> reml_priors_var, bool no_constrain, bool within_family, bool inbred, bool no_adj_covar)
{
    _within_family=within_family;
    _reml_max_iter=MaxIter;
    unsigned long i = 0, j = 0, k = 0;
    bool grm_flag=(!grm_file.empty());
    bool qcovar_flag=(!qcovar_file.empty());
    bool covar_flag=(!covar_file.empty());
    if (!qcovar_flag && !covar_flag) no_adj_covar=false;
    if (m_grm_flag) grm_flag = false;
    bool subtract_grm_flag = (!subtract_grm_file.empty());
    if (subtract_grm_flag && m_grm_flag) LOGGER.e(0, "the --mlma-subtract-grm option cannot be used in combination with the --mgrm option.");
    
    // Read data
    int qcovar_num=0, covar_num=0;
    vector<string> phen_ID, qcovar_ID, covar_ID, grm_id;
    vector< vector<string> > phen_buf, qcovar, covar; // save individuals by column
    vector<string> grm_files;
    
    if(phen_file.empty()){
        LOGGER.e(0, "no file name in --pheno.");
    }
    read_phen(phen_file, phen_ID, phen_buf, mphen);
    update_id_map_kp(phen_ID, _id_map, _keep);
    if(qcovar_flag){
        qcovar_num=read_covar(qcovar_file, qcovar_ID, qcovar, true);
        update_id_map_kp(qcovar_ID, _id_map, _keep);
    }
    if(covar_flag){
        covar_num=read_covar(covar_file, covar_ID, covar, false);
        update_id_map_kp(covar_ID, _id_map, _keep);
    }
    // grm operations will overwrite the _keep
    if(_keep.size() < 1){
        LOGGER.e(0, "no individual is in common among the input files.");
    }

    if(subtract_grm_flag){
        grm_files.push_back(grm_file);
        grm_files.push_back(subtract_grm_file);
        for (i = 0; i < grm_files.size(); i++) {
            read_grm(grm_files[i], grm_id, false, true, true);
            update_id_map_kp(grm_id, _id_map, _keep);
        }        
    }
    else{
        if(grm_flag){
            grm_files.push_back(grm_file);
            read_grm(grm_file, grm_id, true, false, true);
            update_id_map_kp(grm_id, _id_map, _keep);
        }
        else if (m_grm_flag) {
            read_grm_filenames(grm_file, grm_files, false);
            for (i = 0; i < grm_files.size(); i++) {
                read_grm(grm_files[i], grm_id, false, true, true);
                update_id_map_kp(grm_id, _id_map, _keep);
            }
        }
        else{
            grm_files.push_back("NA");
            make_grm_mkl(inbred);
            for(i=0; i<_keep.size(); i++) grm_id.push_back(_fid[_keep[i]]+":"+_pid[_keep[i]]);
        }
    }
    
    REMLSampleLayout::SampleMap sample_map =
        REMLSampleLayout::makeSampleMap(_fid, _pid, _keep);
    vector<string> uni_id = std::move(sample_map.ids);
    map<string, int> uni_id_map = std::move(sample_map.idRows);
    _n=_keep.size();
    if(_n<1) LOGGER.e(0, "no individual is in common in the input files.");
    LOGGER<<_n<<" individuals are in common in these files."<<endl;
    
    // construct model terms
    _y = REMLSampleLayout::fillPhenotype<eigenVector::Scalar>(uni_id_map, _n, phen_ID, phen_buf, mphen);

    _r_indx.clear();
    vector<int> kp;
    if (subtract_grm_flag) {
        for(i=0; i < 2; i++) _r_indx.push_back(i);
        _A.resize(_r_indx.size());

        LOGGER << "\nReading the primary GRM from [" << grm_files[1] << "] ..." << endl;
        read_grm(grm_files[1], grm_id, true, false, false);

        StrFunc::match(uni_id, grm_id, kp);
        auto aligned = MLMA::alignGrm(_grm, _grm_N, kp);
        _A[0] = std::move(aligned.values);
        MatrixXf A_N_buf = std::move(aligned.counts);

        LOGGER << "\nReading the secondary GRM from [" << grm_files[0] << "] ..." << endl;
        read_grm(grm_files[0], grm_id, true, false, false);
        LOGGER<<"\nSubtracting [" << grm_files[1] << "] from [" << grm_files[0] << "] ..." << endl;
        StrFunc::match(uni_id, grm_id, kp);
        MLMA::subtractGrm((_A[0]), A_N_buf, _grm, _grm_N, kp);
        _grm.resize(0,0);
        _grm_N.resize(0,0);
    }
    else {
        for(i=0; i < grm_files.size() + 1; i++) _r_indx.push_back(i);
        _A.resize(_r_indx.size());
        if(grm_flag){
            StrFunc::match(uni_id, grm_id, kp);
            _A[0] = MLMA::copyGrm<eigenMatrix::Scalar>(_grm, kp);
            _grm.resize(0,0);
        }
        else if(m_grm_flag){
            LOGGER << "There are " << grm_files.size() << " GRM file names specified in the file [" + grm_file + "]." << endl;
            for (i = 0; i < grm_files.size(); i++) {
                LOGGER << "Reading the GRM from the " << i + 1 << "th file ..." << endl;
                read_grm(grm_files[i], grm_id, true, false, true);
                StrFunc::match(uni_id, grm_id, kp);
                _A[i] = MLMA::alignGrm<eigenMatrix::Scalar>(_grm, kp);
            }
        }
        else{
            StrFunc::match(uni_id, grm_id, kp);
            _A[0] = MLMA::copyFlatGrm<eigenMatrix::Scalar>(_grm_mkl, _n, kp);
            delete[] _grm_mkl;
        }
    }
    _A[_r_indx.size()-1]=eigenMatrix::Identity(_n, _n);
    
    // construct X matrix
    vector<eigenMatrix> E_float;
    eigenMatrix qE_float;
    construct_X(_n, uni_id_map, qcovar_flag, qcovar_num, qcovar_ID, qcovar, covar_flag, covar_num, covar_ID, covar, E_float, qE_float);
    
    // names of variance component
    const MLMA::VarianceNames variance_names = MLMA::varianceNames(static_cast<int>(grm_files.size()));
    _var_name.insert(_var_name.end(), variance_names.variance.begin(), variance_names.variance.end());
    _hsq_name.insert(_hsq_name.end(), variance_names.heritability.begin(), variance_names.heritability.end());
    
    // within family
    if(_within_family) detect_family();
    
    // run REML algorithm
    LOGGER << "\nPerforming MLM association analyses" << (subtract_grm_flag?"":" (including the candidate SNP)") << " ..."<<endl;
    unsigned long n=_keep.size(), m=_include.size();
	reml(false, true, true, reml_priors, reml_priors_var, -2.0, -2.0, no_constrain, true, true);
    _P.resize(0,0);
    _A.clear();
    std::vector<float> y = MLMA::associationPhenotype<eigenVector::Scalar>(_y, _X, _b, no_adj_covar);
    
/*    if(grm_flag || m_grm_flag){
        LOGGER<<endl;
        _geno_mkl=new float[n*m];
        make_XMat_mkl(_geno_mkl, false);
        #pragma omp parallel for private(j, k)
        for(i=0; i<n; i++){
            for(j=0; j<m; j++){
                k=i*m+j;
                if(_geno_mkl[k]<1e5) _geno_mkl[k]-=_mu[_include[j]];
                else _geno_mkl[k]=0.0;
            }
        }
    }*/
    
    if (_mu.empty()) calcu_mu();
    eigenVector beta, se, pval;
    if(no_adj_covar) mlma_calcu_stat_covar(y.data(), _geno_mkl, n, m, beta, se, pval);
    else mlma_calcu_stat(y.data(), _geno_mkl, n, m, beta, se, pval);
    delete[] _geno_mkl;
    
    string filename=_out+".mlma";
    LOGGER<<"\nSaving the results of the mixed linear model association analyses of "<<m<<" SNPs to ["+filename+"] ..."<<endl;
    ofstream ofile(filename.c_str());
    if(!ofile) LOGGER.e(0, "cannot open the file ["+filename+"] to write.");
    MLMA::writeAssociationHeader(ofile);
	for(i=0; i<m; i++){
        j=_include[i];
        MLMA::AssociationRecord record{_chr[j], _snp_name[j], _bp[j], _ref_A[j], _other_A[j], 0.5*_mu[j], beta[i], se[i], pval[i]};
        MLMA::writeAssociationRow(ofile, record);
    }
    ofile.close();
}

void gcta::mlma_calcu_stat(float *y, float *geno_mkl, unsigned long n, unsigned long m, eigenVector &beta, eigenVector &se, eigenVector &pval)
{
    MLMA::BlockReader reader = [this](int start, int count) {
        vector<int> indices(count);
        for(int k = start, l = 0; l < count; k++, l++) indices[l] = k;
        MatrixXf block;
        make_XMat_subset(block, indices, false);
        return block;
    };
    MLMA::Input<eigenVector::Scalar> input{y, _Vi, static_cast<int>(n), static_cast<int>(m), reader};
    MLMA::Result<eigenVector::Scalar> result = MLMA::run(input);
    beta = std::move(result.beta);
    se = std::move(result.se);
    pval = std::move(result.pval);
}

void gcta::mlma_calcu_stat_covar(float *y, float *geno_mkl, unsigned long n, unsigned long m, eigenVector &beta, eigenVector &se, eigenVector &pval)
{
    MLMA::BlockReader reader = [this](int start, int count) {
        vector<int> indices(count);
        for(int k = start, l = 0; l < count; k++, l++) indices[l] = k;
        MatrixXf block;
        make_XMat_subset(block, indices, false);
        return block;
    };
    MLMA::Inverse inverse = [this](int size, float *matrix) {
        double logdet = 0.0;
        return MLMA::invertFlatLU(size, matrix, logdet);
    };
    MLMA::CovariateInput<eigenVector::Scalar> input{
        y, _Vi, _X, static_cast<int>(_X_c), static_cast<int>(n), static_cast<int>(m), reader, inverse,
    };
    MLMA::Result<eigenVector::Scalar> result = MLMA::runWithCovariates(input);
    beta = std::move(result.beta);
    se = std::move(result.se);
    pval = std::move(result.pval);
}

void gcta::mlma_loco(string phen_file, string qcovar_file, string covar_file, int mphen, int MaxIter, vector<double> reml_priors, vector<double> reml_priors_var, bool no_constrain, bool inbred, bool no_adj_covar)
{
    unsigned long i=0, j=0, k=0, c1=0, n=0;
    _reml_max_iter=MaxIter;
    bool qcovar_flag=(!qcovar_file.empty());
    bool covar_flag=(!covar_file.empty());
    if(!qcovar_flag && !covar_flag) no_adj_covar=false;
    
    // Read data
    int qcovar_num=0, covar_num=0;
    vector<string> phen_ID, qcovar_ID, covar_ID, grm_id;
    vector< vector<string> > phen_buf, qcovar, covar; // save individuals by column

    if(phen_file.empty()){
        LOGGER.e(0, "no file name in --pheno.");
    }
    
    read_phen(phen_file, phen_ID, phen_buf, mphen);
    update_id_map_kp(phen_ID, _id_map, _keep);
    if(qcovar_flag){
        qcovar_num=read_covar(qcovar_file, qcovar_ID, qcovar, true);
        update_id_map_kp(qcovar_ID, _id_map, _keep);
    }
    if(covar_flag){
        covar_num=read_covar(covar_file, covar_ID, covar, false);
        update_id_map_kp(covar_ID, _id_map, _keep);
    }
    n=_keep.size();
    _n=_keep.size();
    if(_n<1) LOGGER.e(0, "no individual is in common among the input files.");
    LOGGER<<_n<<" individuals are in common in these files."<<endl;
    
    vector<int> chrs;
    MLMA::LocoChromosomes loco_chromosomes = MLMA::locoChromosomes(_chr, _autosome_num);
    if(loco_chromosomes.unique.size()<2) LOGGER.e(0, "There is only one chromosome. The MLM leave-on-chromosome-out (LOCO) analysis requires at least two chromosomes.");
    chrs = loco_chromosomes.autosomes;
    vector<int> include_o(_include);
    map<string, int> snp_name_map_o(_snp_name_map);
    LOGGER<<endl;
    if(_mu.empty()) calcu_mu();
    LOGGER<<"\nCalculating the genetic relationship matrix for each of the "<<chrs.size()<<" chromosomes ... "<<endl;
    MLMALOCO::State state = MLMALOCO::build(chrs, [&](int chr) {
        LOGGER<<"Chr "<<chr<<":"<<endl;
        extract_chr(chr, chr);
        make_grm_mkl(inbred);

        vector<int> markers(_include);
        const unsigned long marker_count = static_cast<unsigned long>(_include.size());
        _include=include_o;
        _snp_name_map=snp_name_map_o;
        MLMALOCO::Built built{std::move(markers), marker_count,
            std::unique_ptr<float[]>(_grm_mkl), std::unique_ptr<float[]>(_geno_mkl)};
        _grm_mkl=NULL;
        _geno_mkl=NULL;
        return built;
    });
    for(i=0; i<_keep.size(); i++) grm_id.push_back(_fid[_keep[i]]+":"+_pid[_keep[i]]);
    
    REMLSampleLayout::SampleMap sample_map =
        REMLSampleLayout::makeSampleMap(_fid, _pid, _keep);
    vector<string> uni_id = std::move(sample_map.ids);
    map<string, int> uni_id_map = std::move(sample_map.idRows);
    
    // construct model terms
    _y = REMLSampleLayout::fillPhenotype<eigenVector::Scalar>(uni_id_map, _n, phen_ID, phen_buf, mphen);
    
    // construct X matrix
    vector<eigenMatrix> E_float;
    eigenMatrix qE_float;
    construct_X(_n, uni_id_map, qcovar_flag, qcovar_num, qcovar_ID, qcovar, covar_flag, covar_num, covar_ID, covar, E_float, qE_float);
    
    // names of variance component
    const MLMA::VarianceNames variance_names = MLMA::varianceNames(1);
    _var_name.insert(_var_name.end(), variance_names.variance.begin(), variance_names.variance.end());
    _hsq_name.insert(_hsq_name.end(), variance_names.heritability.begin(), variance_names.heritability.end());
    
    // MLM association
    LOGGER<<"\nPerforming MLM association analyses (leave-one-chromosome-out) ..."<<endl;
    
    vector<int> kp;
    StrFunc::match(uni_id, grm_id, kp);
    _r_indx.resize(2);
    for(i=0; i<2; i++) _r_indx[i]=i;
    _A.resize(_r_indx.size());
    _A[1]=eigenMatrix::Identity(_n, _n);
    
    vector<MLMALOCO::Evaluation<eigenMatrix::Scalar>> evaluations =
        MLMALOCO::evaluate<eigenMatrix::Scalar>(std::move(state), kp, _n,
            reml_priors, reml_priors_var,
            [&](int chr, MLMA::Matrix<eigenMatrix::Scalar> loco_grm, float *genotypes,
                unsigned long n, vector<double> &priors, vector<double> &priors_var) {
                LOGGER<<"\n-----------------------------------\n#Chr "<<chr<<":"<<endl;
                extract_chr(chr, chr);

                _A[0]=std::move(loco_grm);

                // run REML algorithm
                reml(false, true, true, priors, priors_var, -2.0, -2.0, no_constrain, true, true);
                std::vector<float> y = MLMA::associationPhenotype<eigenVector::Scalar>(_y, _X, _b, no_adj_covar);
                priors.clear();
                priors_var=_varcmp;
                _P.resize(0,0);
                _A[0].resize(0,0);

                eigenVector beta, se, pval;
                if(no_adj_covar)  mlma_calcu_stat_covar(y.data(), genotypes, n, _include.size(), beta, se, pval);
                else mlma_calcu_stat(y.data(), genotypes, n, _include.size(), beta, se, pval);

                _include=include_o;
                _snp_name_map=snp_name_map_o;
                LOGGER<<"-----------------------------------"<<endl;
                return MLMA::Result<eigenMatrix::Scalar>{
                    std::move(beta), std::move(se), std::move(pval)};
            });

    string filename=_out+".loco.mlma";
    LOGGER<<"\nSaving the results of the mixed linear model association analyses of "<<_include.size()<<" SNPs to ["+filename+"] ..."<<endl;
    ofstream ofile(filename.c_str());
    if(!ofile) LOGGER.e(0, "cannot open the file ["+filename+"] to write.");
    MLMA::writeAssociationHeader(ofile);
    for(c1=0; c1<evaluations.size(); c1++){
        for(i=0; i<evaluations[c1].markers.size(); i++){
            j=evaluations[c1].markers[i];
            MLMA::AssociationRecord record{_chr[j], _snp_name[j], _bp[j], _ref_A[j], _other_A[j], 0.5*_mu[j], evaluations[c1].association.beta[i], evaluations[c1].association.se[i], evaluations[c1].association.pval[i]};
            MLMA::writeAssociationRow(ofile, record);
        }
    }
    ofile.close();
}


