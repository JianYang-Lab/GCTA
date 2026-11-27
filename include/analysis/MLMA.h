#ifndef MLMA_H
#define MLMA_H

#include <Eigen/Dense>

#include <functional>

namespace MLMA {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    using BlockReader = std::function<Eigen::MatrixXf(int, int)>;
    using Inverse = std::function<bool(int, float *)>;

    template<typename Scalar>
    struct Input {
        const float *phenotype;
        Matrix<Scalar> &inverseVariance;
        int sampleCount;
        int markerCount;
        const BlockReader &readBlock;
    };

    template<typename Scalar>
    struct CovariateInput {
        const float *phenotype;
        Matrix<Scalar> &inverseVariance;
        Matrix<Scalar> &fixedEffects;
        int covariateCount;
        int sampleCount;
        int markerCount;
        const BlockReader &readBlock;
        const Inverse &invert;
    };

    template<typename Scalar>
    struct Result {
        Vector<Scalar> beta;
        Vector<Scalar> se;
        Vector<Scalar> pval;
    };

    template<typename Scalar>
    Result<Scalar> run(const Input<Scalar> &input);
    template<typename Scalar>
    Result<Scalar> runWithCovariates(const CovariateInput<Scalar> &input);

    extern template Result<float> run<float>(const Input<float> &);
    extern template Result<double> run<double>(const Input<double> &);
    extern template Result<float> runWithCovariates<float>(const CovariateInput<float> &);
    extern template Result<double> runWithCovariates<double>(const CovariateInput<double> &);
}

#endif
