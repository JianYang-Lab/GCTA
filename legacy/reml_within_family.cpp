/*
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * Within-family REML analysis
 *
 * 2012 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */

#include "gcta.h"

#include "analysis/WithinFamilyREML.h"

void gcta::detect_family()
{
    _fam_brk_pnt.clear();
    WithinFamilyREML::sparsify(_A, _Asp, _r_indx, _n);
    _A.clear();
}

bool gcta::calcu_Vi_within_family(eigenMatrix &Vi, eigenVector &prev_varcmp, double &logdet, int &iter)
{
    return WithinFamilyREML::invert(_r_indx, _Asp, _n, prev_varcmp, Vi, logdet);
}
