#ifndef REML_BENDING_H
#define REML_BENDING_H

#include <Eigen/Dense>

#include <vector>

namespace REMLBending {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    template<typename Scalar>
    bool bendEigenvalues(Vector<Scalar> &eval, double diagonalScale);

    template<typename Scalar>
    void bendComponents(std::vector<Matrix<Scalar>> &components,
                        const std::vector<int> &componentIndices,
                        double diagonalScale, Matrix<Scalar> &inverseV,
                        Matrix<Scalar> &projection);

    extern template bool bendEigenvalues<float>(Vector<float> &, double);
    extern template bool bendEigenvalues<double>(Vector<double> &, double);
    extern template void bendComponents<float>(
        std::vector<Matrix<float>> &, const std::vector<int> &, double,
        Matrix<float> &, Matrix<float> &);
    extern template void bendComponents<double>(
        std::vector<Matrix<double>> &, const std::vector<int> &, double,
        Matrix<double> &, Matrix<double> &);
}

#endif
