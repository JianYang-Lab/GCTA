#ifndef GCTA2_ANALYSIS_HE_H
#define GCTA2_ANALYSIS_HE_H

#include <vector>

namespace HE {
    double regress(std::vector<double> &Zij, std::vector<double> &Aij, bool &isSig);
    double regress(std::vector<double> &Zij, std::vector<double> &Aij, bool &isSig, double &pvalue);
}

#endif
