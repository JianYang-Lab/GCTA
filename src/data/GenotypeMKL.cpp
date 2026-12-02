/*
 *  GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * Implementations of functions for MKL
 *
 * 2014 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */

#include "data/GenotypeData.h"

#include "analysis/MLMAGenotype.h"
#include "analysis/MLMAGrm.h"

#include <vector>

void GenotypeData::make_XMat_mkl(float* X) {
    if (_mu.empty()) calcu_mu();

    MLMAGenotype::recode(X, _keep, _include, _dosage_flag, _geno_dose, _snp_1, _snp_2, _allele1, _ref_A);
}

void GenotypeData::std_XMat_mkl(float* X, std::vector<double>& sd_SNP, bool miss_with_mu) {
    if (_mu.empty()) calcu_mu();

    MLMAGenotype::standardize(X, sd_SNP, miss_with_mu, _keep, _include, _mu, _dosage_flag);
}

////////////
// GRM
void GenotypeData::make_grm_mkl(bool inbred) {
    check_autosome();

    unsigned long n = _keep.size(), m = _include.size();
    _geno_mkl = new float[n * m]; // alloc memory to X matrix
    _grm_mkl = new float[n * n];  // alloc memory to A
    _grm_N.resize(n, n);

    make_XMat_mkl(_geno_mkl);
    std::vector<double> sd_SNP;
    std_XMat_mkl(_geno_mkl, sd_SNP, false);

    MLMAGrm::assemble(_geno_mkl, _grm_mkl, _grm_N, sd_SNP, inbred, n, m);
}
