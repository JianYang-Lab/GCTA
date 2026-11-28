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
