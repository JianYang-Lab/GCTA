#pragma once

#include <Eigen/Dense>

#include <functional>
#include <vector>

namespace SBLUP {
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
template <typename Scalar>
using StandardizedReader = std::function<Vector<Scalar>(int)>;

template <typename Scalar>
struct Input {
    const Vector<Scalar>& genotypeVariance;
    const Vector<Scalar>& Nd;
    const Vector<Scalar>& referenceGenotypeVariance;
    const Vector<Scalar>& reportedSampleSize;
    const Vector<Scalar>& beta;
    const std::vector<int>& include;
    const std::vector<int>& chromosomes;
    const std::vector<int>& positions;
    int sampleCount;
    int windowSize;
    double lambda;
    const StandardizedReader<Scalar>& readStandardized;
};

template <typename Scalar>
Vector<Scalar> estimate(const Input<Scalar>& input);

extern template Vector<float> estimate<float>(const Input<float>&);
extern template Vector<double> estimate<double>(const Input<double>&);
} // namespace SBLUP
