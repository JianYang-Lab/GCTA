/*
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * Implementations of functions for PCA
 *
 * 2013 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */


#include "gcta.h"

#include "analysis/Population.h"

// paa: proportion of ancestral alleles
void gcta::paa(string aa_file)
{
    check_autosome();
    if(_mu.empty()) calcu_mu();
    Population::PaaInput input{_include, _keep, _snp_1, _snp_2, _snp_name_map, _ref_A, _mu, _fid, _pid};
    Population::writePaa(aa_file, input, _out);
}

// inbreeding coefficient
void gcta::ibc(bool ibc_all)
{
    check_autosome();
    if(_mu.empty()) calcu_mu();
    Population::IbcInput input{_include, _keep, _snp_1, _snp_2, _allele2, _ref_A, _mu, _fid, _pid};
    Population::writeIbc(ibc_all, input, _out);
}

void gcta::Fst(string filename)
{
    vector<string> subpopu, subpopu_name;
    read_subpopu(filename, subpopu, subpopu_name);

    eigenMatrix S;
    coeff_mat(subpopu, S, "too many subpopulations specified in the file ["+filename+"].", "at least two sub-populations are required.");
    if(_mu.empty()) calcu_mu();
    Population::FstInput input{_include, _keep, _snp_1, _snp_2, _allele1, _ref_A, _mu,
        _chr, _snp_name, _bp, S, subpopu_name};
    Population::writeFst(input, _out);
}

void gcta::read_subpopu(string filename, vector<string> &subpopu, vector<string> &subpopu_name)
{
    LOGGER<<"Reading sub-population information from ["+filename+"]."<<endl;
    ifstream ifstream_subpopu(filename.c_str());
    if(!ifstream_subpopu) LOGGER.e(0, "cannot open the file ["+filename+"] to read.");
    
    vector<string> ID;
    vector< vector<string> > subpopu_buf;
    read_fac(ifstream_subpopu, ID, subpopu_buf);
    update_id_map_kp(ID, _id_map, _keep);
    LOGGER<<"Sub-population information for "<<_keep.size()<<" individuals matched to the genotype data."<<endl;
    
    Population::SubpopulationMapping mapping =
        Population::mapSubpopulations(_fid, _pid, _keep, ID, subpopu_buf);
    subpopu = mapping.labels;
    subpopu_name = mapping.names;
 }

 void gcta::std_XMat_subpopu(string subpopu_file, MatrixXf &X, eigenVector &sd_SNP, bool grm_xchr_flag, bool miss_with_mu, bool divid_by_std)
{
    vector<string> subpopu, subpopu_name;
    read_subpopu(subpopu_file, subpopu, subpopu_name);
   
    eigenMatrix S;
    coeff_mat(subpopu, S, "too many subpopulations specified in the file ["+subpopu_file+"].", "at least two sub-populations are required.");

    if (_mu.empty()) calcu_mu();

    Population::standardizeSubpopulations<eigenVector::Scalar>(
        X, sd_SNP, S, _include, _mu, _dosage_flag, divid_by_std, miss_with_mu);

    if (!grm_xchr_flag) return;

    // for the X-chromosome
    check_sex();
    Population::scaleChromosomeX(X, _sex, _keep, miss_with_mu);
}

