#ifndef SBLUP_H
#define SBLUP_H

#include <Eigen/Dense>

#include <functional>
#include <vector>

namespace SBLUP {
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    template<typename Scalar>
    using StandardizedReader = std::function<Vector<Scalar>(int)>;

    template<typename Scalar>
    struct Input {
        const Vector<Scalar> &MSX;
        const Vector<Scalar> &Nd;
        const Vector<Scalar> &MSX_B;
        const Vector<Scalar> &N_o;
        const Vector<Scalar> &beta;
        const std::vector<int> &include;
        const std::vector<int> &chromosomes;
        const std::vector<int> &positions;
        int sampleCount;
        int windowSize;
        double lambda;
        const StandardizedReader<Scalar> &readStandardized;
    };

    template<typename Scalar>
    Vector<Scalar> estimate(const Input<Scalar> &input);

    extern template Vector<float> estimate<float>(const Input<float> &);
    extern template Vector<double> estimate<double>(const Input<double> &);
}

#endif
