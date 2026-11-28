#include "analysis/REMLBending.h"

#include <Eigen/Dense>

template<typename Scalar>
bool REMLBending::bendEigenvalues(Vector<Scalar> &eval, double diagonalScale) {
    int j = 0;
    double eval_m = eval.mean();
    if (eval.minCoeff() > 1e-6) return false;
    double S = 0.0, P = 0.0;
    for (j = 0; j < eval.size(); j++) {
        if (eval[j] >= 0) continue;
        S += eval[j];
        P = -eval[j];
    }
    double W = S * S / diagonalScale + 1;
    for (j = 0; j < eval.size(); j++) {
        if (eval[j] >= 0) continue;
        eval[j] = P * (S - eval[j])*(S - eval[j]) / W;
    }
    eval *= eval_m / eval.mean();
    return true;
}

template bool REMLBending::bendEigenvalues<float>(Vector<float> &, double);
template bool REMLBending::bendEigenvalues<double>(Vector<double> &, double);
