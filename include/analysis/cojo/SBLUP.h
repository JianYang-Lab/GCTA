#pragma once

#include <Eigen/Dense>

#include <functional>
#include <vector>

namespace sblup {
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
template <typename Scalar>
using StandardizedReader = std::function<Vector<Scalar>(int)>;

template <typename Scalar>
struct Input {
    const Vector<Scalar>& genotype_variance_;
    const Vector<Scalar>& nd_;
    const Vector<Scalar>& reference_genotype_variance_;
    const Vector<Scalar>& reported_sample_size_;
    const Vector<Scalar>& beta_;
    const std::vector<int>& include_;
    const std::vector<int>& chromosomes_;
    const std::vector<int>& positions_;
    int sample_count_;
    int window_size_;
    double lambda_;
    const StandardizedReader<Scalar>& read_standardized_;
};

template <typename Scalar>
Vector<Scalar> estimate(const Input<Scalar>& input);

extern template Vector<float> estimate<float>(const Input<float>&);
extern template Vector<double> estimate<double>(const Input<double>&);
} // namespace sblup
