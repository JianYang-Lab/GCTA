/*
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * Implementations of functions for REML analysis
 *
 * 2010 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file COPYING for more
 * details
 */

#include "gcta.h"

#include "analysis/REMLAnalysis.h"
#include "analysis/REMLDesign.h"
#include "analysis/REMLInput.h"
#include "analysis/REMLInversion.h"
#include "analysis/REMLReport.h"
#include "analysis/SNPBLUP.h"

#include <utility>

void gcta::set_reml_diag_mul(double value){
    _reml_diag_mul = value;
}

void gcta::set_reml_diagV_adj(int method){
    _reml_diagV_adj = method;
}

void gcta::set_reml_force_inv()
{
    _reml_force_inv = true;
}

void gcta::set_reml_allow_constrain_run(){
    _reml_allow_constrain_run = true;
}

void gcta::set_reml_force_converge()
{
    _reml_force_converge = true;
}

void gcta::set_reml_no_converge()
{
    _reml_no_converge = true;
}

void gcta::set_reml_fixed_var()
{
    _reml_fixed_var = true;
}

void gcta::set_reml_mtd(int reml_mtd)
{
    _reml_mtd = reml_mtd;
}

void gcta::set_reml_inv_method(int method){
    _reml_inv_mtd = method;
}
    

void gcta::read_phen(string phen_file, vector<string> &phen_ID, vector< vector<string> > &phen_buf, int mphen, int mphen2) {
    REMLInput::Phenotypes phenotypes = REMLInput::readPhenotypes(
        phen_file, mphen,
        _bivar_reml ? std::optional<int>(mphen2) : std::nullopt);
    phen_ID = std::move(phenotypes.rows.ids);
    phen_buf = std::move(phenotypes.rows.values);

    if (_id_map.empty()) {
        _fid = std::move(phenotypes.familyIds);
        _pid = std::move(phenotypes.individualIds);
        _indi_num = _fid.size();
        init_keep();
    }
}

int gcta::read_covar(string covar_file, vector<string> &covar_ID, vector< vector<string> > &covar, bool qcovar_flag) {
    REMLInput::Rows rows;
    const int covar_num = REMLInput::readCovariates(covar_file, rows, qcovar_flag);
    covar_ID = std::move(rows.ids);
    covar = std::move(rows.values);
    return covar_num;
}

int gcta::read_fac(ifstream &ifstrm, vector<string> &ID, vector< vector<string> > &fac) {
    REMLInput::Rows rows;
    rows.ids = std::move(ID);
    rows.values = std::move(fac);
    const int fac_num = REMLInput::readFactor(ifstrm, rows);
    ID = std::move(rows.ids);
    fac = std::move(rows.values);
    return fac_num;
}

void gcta::construct_X(int n, map<string, int> &uni_id_map, bool qcovar_flag, int qcovar_num, vector<string> &qcovar_ID, vector< vector<string> > &qcovar, bool covar_flag, int covar_num, vector<string> &covar_ID, vector< vector<string> > &covar, vector<eigenMatrix> &E_float, eigenMatrix &qE_float) {
    REMLDesign::Design<eigenMatrix::Scalar> design =
        REMLDesign::constructDesign<eigenMatrix::Scalar>(
            n, uni_id_map, qcovar_flag, qcovar_num, qcovar_ID, qcovar,
            covar_flag, covar_num, covar_ID, covar, E_float, qE_float);
    _X_c = design.columnCount;
    _X = std::move(design.matrix);
}

void gcta::coeff_mat(const vector<string> &vec, eigenMatrix &coeff_mat, string errmsg1, string errmsg2) {
    coeff_mat = REMLDesign::coefficientMatrix<eigenMatrix::Scalar>(
        vec, errmsg1, errmsg2);
}

void gcta::reml(bool pred_rand_eff, bool est_fix_eff, bool est_fix_eff_var, vector<double> &reml_priors, vector<double> &reml_priors_var, double prevalence, double prevalence2, bool no_constrain, bool no_lrt, bool mlmassoc)
{
    // MLMA returns before CV and may never initialize _cv_blup.
    const REMLAnalysis::Input<eigenMatrix::Scalar> input{
        _A, _r_indx, _r_indx_drop, _X, _y, _var_name, _hsq_name, _n,
        _y_Ssq, _y2_Ssq, reml_priors, reml_priors_var,
        _bivar_reml, _within_family, _ignore_Ce, _bivar_no_constrain,
        _reml_max_iter, _reml_fixed_var, _reml_force_converge, _reml_no_converge,
        _reml_allow_constrain_run,
        REMLInversion::Policy{_reml_inv_mtd, _reml_diagV_adj, _reml_diag_mul},
        _Vi, _P, _reml_mtd, _reml_AI_not_invertible, _V_inv_mtd,
        _Asp, _Asp_prev, _bivar_pos, _bivar_pos_prev, _fixed_rg_val,
        pred_rand_eff, est_fix_eff, est_fix_eff_var, no_constrain, no_lrt,
        mlmassoc, mlmassoc ? false : _cv_blup, _b,
        REMLReport::CaseControl{_flag_CC, _ncase, prevalence},
        REMLReport::CaseControl{_flag_CC2, _ncase2, prevalence2},
        _fid, _pid, _keep, _out};
    REMLAnalysis::Result<eigenMatrix::Scalar> result = REMLAnalysis::run(input);
    if (mlmassoc) eigenVector2Vector(result.variance, _varcmp);
}

// blue estimate of SNP effect

void gcta::blup_snp_geno() {
    check_autosome();

    if (_mu.empty()) calcu_mu();

    SNPBLUP::Input input{_include, _keep, _mu};
    eigenMatrix b_SNP = SNPBLUP::hardCalls(input, _snp_1, _snp_2, _allele1, _ref_A, _varcmp_Py);
    output_blup_snp(b_SNP);
}

void gcta::blup_snp_dosage() {
    check_autosome();

    if (_mu.empty()) calcu_mu();

    SNPBLUP::Input input{_include, _keep, _mu};
    eigenMatrix b_SNP = SNPBLUP::dosage(input, _geno_dose, _varcmp_Py);
    output_blup_snp(b_SNP);
}

void gcta::output_blup_snp(eigenMatrix &b_SNP) {
    SNPBLUP::write(b_SNP, _include, _snp_name, _ref_A, _out);
}

