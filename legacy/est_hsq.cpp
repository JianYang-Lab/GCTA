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

#include "analysis/SNPBLUP.h"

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

