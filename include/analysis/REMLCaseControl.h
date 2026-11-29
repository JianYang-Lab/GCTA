#ifndef REML_CASE_CONTROL_H
#define REML_CASE_CONTROL_H

#include <Eigen/Dense>

namespace REMLCaseControl {
    // Legacy disease-phenotype detection. Exactly two distinct values always
    // count as a case-control phenotype: values approximately {0,1} use the
    // sum as the case count, values approximately {1,2} use the sum minus the
    // sample size, and every other pair keeps a zero case count. More than two
    // values return false without logging or touching caseProportion. Fewer
    // than two log the sorted distinct values and exit through the logger.
    //
    // The case sum is taken in Scalar, as the legacy code did, rather than
    // converting the phenotype to double first. A univariate call prints the
    // disease-phenotype prefix; a bivariate call suppresses it.
    template<typename Scalar>
    bool classify(const Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &phenotype,
                  bool bivariate, double &caseProportion);

    extern template bool classify<float>(
        const Eigen::Matrix<float, Eigen::Dynamic, 1> &, bool, double &);
    extern template bool classify<double>(
        const Eigen::Matrix<double, Eigen::Dynamic, 1> &, bool, double &);
}

#endif
