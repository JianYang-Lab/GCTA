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
    if (mu_.empty()) calcu_mu();

    MLMAGenotype::recode(X, keep_, include_, dosage_flag_, geno_dose_, snp_1_, snp_2_, allele1_, ref_A_);
}

void GenotypeData::std_XMat_mkl(float* X, std::vector<double>& sd_SNP, bool miss_with_mu) {
    if (mu_.empty()) calcu_mu();

    MLMAGenotype::standardize(X, sd_SNP, miss_with_mu, keep_, include_, mu_, dosage_flag_);
}

////////////
// GRM
void GenotypeData::make_grm_mkl(bool inbred) {
    check_autosome();

    unsigned long n = keep_.size(), m = include_.size();
    geno_mkl_ = new float[n * m]; // alloc memory to X matrix
    grm_mkl_ = new float[n * n];  // alloc memory to A
    grm_N_.resize(n, n);

    make_XMat_mkl(geno_mkl_);
    std::vector<double> sd_SNP;
    std_XMat_mkl(geno_mkl_, sd_SNP, false);

    MLMAGrm::assemble(geno_mkl_, grm_mkl_, grm_N_, sd_SNP, inbred, n, m);
}
