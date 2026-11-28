#ifndef REML_BENDING_H
#define REML_BENDING_H

#include <Eigen/Dense>

namespace REMLBending {
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    template<typename Scalar>
    bool bendEigenvalues(Vector<Scalar> &eval, double diagonalScale);

    extern template bool bendEigenvalues<float>(Vector<float> &, double);
    extern template bool bendEigenvalues<double>(Vector<double> &, double);
}

#endif
