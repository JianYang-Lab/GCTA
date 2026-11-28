#ifndef BIVARIATE_REML_H
#define BIVARIATE_REML_H

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <vector>

namespace BivariateREML {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    template<typename Scalar>
    using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;

    template<typename Scalar>
    bool invertV(const std::vector<Sparse<Scalar>> &sparseComponents,
                 const std::vector<int> &componentIndices, int sampleCount,
                 const Vector<Scalar> &previousVariance,
                 Matrix<Scalar> &inverse, double &logdet, int &method);

    extern template bool invertV<float>(const std::vector<Sparse<float>> &,
        const std::vector<int> &, int, const Vector<float> &,
        Matrix<float> &, double &, int &);
    extern template bool invertV<double>(const std::vector<Sparse<double>> &,
        const std::vector<int> &, int, const Vector<double> &,
        Matrix<double> &, double &, int &);
}

#endif
