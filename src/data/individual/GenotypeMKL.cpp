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

#include "analysis/mlma/MLMAGenotype.h"
#include "analysis/mlma/MLMAGrm.h"

#include "data/individual/GenotypeData.h"

#include <vector>

void GenotypeData::make_x_mat_mkl(float* genotypes) {
    if (mu_.empty()) calcu_mu();

    mlma_genotype::recode(genotypes, keep_, include_, dosage_flag_, geno_dose_, snp_1_, snp_2_, allele1_, ref_a_);
}

void GenotypeData::std_x_mat_mkl(float* genotypes, std::vector<double>& sd_snp, bool miss_with_mu) {
    if (mu_.empty()) calcu_mu();

    mlma_genotype::standardize(genotypes, sd_snp, miss_with_mu, keep_, include_, mu_, dosage_flag_);
}

////////////
// GRM
void GenotypeData::make_grm_mkl(bool inbred) {
    check_autosome();

    unsigned long num_indi = keep_.size(), num_snp = include_.size();
    geno_mkl_ = new float[num_indi * num_snp]; // alloc memory to genotypes matrix
    grm_mkl_ = new float[num_indi * num_indi]; // alloc memory to A
    grm_n_.resize(num_indi, num_indi);

    make_x_mat_mkl(geno_mkl_);
    std::vector<double> sd_snp;
    std_x_mat_mkl(geno_mkl_, sd_snp, false);

    mlma_grm::assemble(geno_mkl_, grm_mkl_, grm_n_, sd_snp, inbred, num_indi, num_snp);
}
