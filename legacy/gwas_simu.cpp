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

#include "analysis/GWASSimulation.h"

#include <utility>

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
    GWASSimulation::QtlFile qtl = GWASSimulation::readQtlFile(qtl_file, _snp_name_map);
    vector<string> qtl_name = std::move(qtl.names);
    vector<int> qtl_pos = std::move(qtl.positions), have_eff = std::move(qtl.haveEffects);
    vector<double> qtl_eff = std::move(qtl.effects);
    int qtl_num = qtl_pos.size();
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
