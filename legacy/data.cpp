/*
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * Implementations of functions for data management
 *
 * 2010 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */

#include "gcta.h"

gcta::gcta(int autosome_num, double rm_ld_cutoff, string out)
    : GenotypeData(autosome_num, rm_ld_cutoff, out)
{
}

gcta::~gcta() {

}

void gcta::set_diff_freq(double freq_diff){
    _diff_freq = freq_diff;
}
