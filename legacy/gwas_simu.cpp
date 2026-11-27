/*
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * Implementations of functions for GWAS simulation
 *
 * 2014 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */

#include "gcta.h"

#include "analysis/GeneticDistance.h"
#include "analysis/GWASSimulation.h"

int gcta::read_QTL_file(string qtl_file, vector<string> &qtl_name, vector<int> &qtl_pos, vector<double> &qtl_eff, vector<int> &have_eff)
{
    qtl_name.clear();
    qtl_pos.clear();
    qtl_eff.clear();
    have_eff.clear();

    ifstream i_qtl(qtl_file.c_str());
    if (!i_qtl) LOGGER.e(0, "cannot open the file [" + qtl_file + "] to read.");
    string qtl_buf, str_buf;
    double qtl_eff_buf = 0.0;
    LOGGER << "Reading a list of SNPs (as causal variants) from [" + qtl_file + "]." << endl;
    map<string, int>::iterator iter, End = _snp_name_map.end();
    vector<string> vs_buf;
    vector<int> confirm(_snp_num);
    int icount = 0;
    while (i_qtl) {
        i_qtl >> qtl_buf;
        if (i_qtl.eof()) break;
        iter = _snp_name_map.find(qtl_buf);
        if (getline(i_qtl, str_buf) && StrFunc::split_string(str_buf, vs_buf, " \t\n") > 0) {
            have_eff.push_back(1);
            qtl_eff_buf = atof(vs_buf[0].c_str());
            if (fabs(qtl_eff_buf) > 1e5) LOGGER.e(0, "invalid effect size specified for the causal variant [" + str_buf + "].");
        } else {
            have_eff.push_back(0);
            qtl_eff_buf = 0.0;
        }
        if (iter != End) {
            qtl_name.push_back(qtl_buf);
            qtl_pos.push_back(iter->second);
            qtl_eff.push_back(qtl_eff_buf);
        }
    }
    vector<string> qtl_name_buf=qtl_name;
    stable_sort(qtl_name_buf.begin(), qtl_name_buf.end());
    qtl_name_buf.erase(unique(qtl_name_buf.begin(), qtl_name_buf.end()), qtl_name_buf.end());
    i_qtl.close();
    
    if(qtl_name_buf.size() < qtl_name.size()) LOGGER.e(0, "there are duplicated SNP IDs.");
    LOGGER << qtl_pos.size() << " SNPs (as causal variants) to be included from [" + qtl_file + "]." << endl;
    return (qtl_pos.size());
}

void gcta::output_simu_par(vector<string> &qtl_name, vector<int> &qtl_pos, vector<double> &qtl_eff, double Vp)
{
    GWASSimulation::writeParameters(qtl_name, qtl_pos, qtl_eff, _ref_A, _mu, _out);
}

void gcta::save_phenfile(vector< vector<double> > &y)
{
    GWASSimulation::writePhenotypes(y, _keep, _fid, _pid, _out);
}

void gcta::GWAS_simu(string bfile, int simu_num, string qtl_file, int case_num, int control_num, double hsq, double K, int seed, bool output_causal, bool simu_emb_flag, int eff_mod)
{
    int i = 0, j = 0;
    bool cc_flag = false;
    if (case_num > 0 || control_num > 0) cc_flag = true;

    LOGGER << "Simulation parameters:" << endl;
    LOGGER << "Number of simulation replicate(s) = " << simu_num << " (Default = 1)" << endl;
    LOGGER << "Heritability " << (cc_flag ? "of liability = " : " = ") << hsq << " (Default = 0.1)" << endl;
    if (cc_flag) {
        LOGGER << "Disease prevalence = " << K << " (Default = 0.1)" << endl;
        LOGGER << "Number of cases = " << case_num << endl;
        LOGGER << "Number of controls = " << control_num << endl;
    }
    LOGGER << endl;

    // Read QTL file
    vector<string> qtl_name;
    vector<int> qtl_pos, have_eff;
    vector<double> qtl_eff;
    int qtl_num = read_QTL_file(qtl_file, qtl_name, qtl_pos, qtl_eff, have_eff);
    update_id_map_kp(qtl_name, _snp_name_map, _include);
    
    // Generate QTL effects
    if (hsq > 0.0) {
        int num_gener_qtl_eff = 0;
        for (i = 0; i < qtl_num; i++) {
            if (have_eff[i] == 0) {
                qtl_eff[i] = StatFunc::gasdev(seed);
                num_gener_qtl_eff++;
            }
        }
        if (qtl_num - num_gener_qtl_eff > 0) LOGGER << qtl_num - num_gener_qtl_eff << " user-specified QTL effects." << endl;
        if (num_gener_qtl_eff > 0) LOGGER << num_gener_qtl_eff << " unspecified QTL effects are generated from standard normal distribution." << endl;

        vector<string> vs_buf(qtl_num);
        for (i = 0; i < qtl_num; i++) vs_buf[i] = _snp_name[_include[i]];
        vector<int> indx;
        StrFunc::match(vs_buf, qtl_name, indx);
        qtl_name = vs_buf;
        vector<double> qtl_eff_buf(qtl_eff);
        vector<int> qtl_pos_buf(qtl_pos);
        for (i = 0; i < qtl_num; i++){
            qtl_eff[i] = qtl_eff_buf[indx[i]];
            qtl_pos[i] = qtl_pos_buf[indx[i]]; 
        }
    } else {
        qtl_eff.clear();
        qtl_eff.resize(qtl_num, 0.0);
    }

    // Calculate allele frequency
    MatrixXf X;
    make_XMat(X);
    if(eff_mod == 0){
        eigenVector sd_SNP;
        std_XMat(X, sd_SNP, false, true, true);
    } else {
        eigenVector sd_SNP;
        std_XMat(X, sd_SNP, false, true, false);
    }

    if (simu_emb_flag && !output_causal) update_id_map_rm(qtl_name, _snp_name_map, _include);
    GWASSimulation::NormalGenerator generator = [&seed] { return StatFunc::gasdev(seed); };
    GWASSimulation::Input input{
        simu_num, case_num, control_num, _indi_num, hsq, K, simu_emb_flag,
        qtl_name, qtl_pos, qtl_eff, X, _keep, _include, _ref_A, _fid, _pid, _mu,
        _snp_1, _snp_2, generator, _out,
    };
    GWASSimulation::run(input);
}

void gcta::genet_dst(string bfile, string hapmap_genet_map)
{
    read_bimfile(bfile + ".bim");
    vector<GeneticDistance::Marker> markers(_snp_name.size());
    for (int i = 0; i < _snp_num; i++) {
        markers[i] = {_chr[i], _snp_name[i], _bp[i], _allele1[i], _allele2[i]};
    }
    GeneticDistance::writeHapMap(hapmap_genet_map, _autosome_num, markers, _out);
}
