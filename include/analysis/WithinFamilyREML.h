#ifndef WITHIN_FAMILY_REML_H
#define WITHIN_FAMILY_REML_H

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <vector>

namespace WithinFamilyREML {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    template<typename Scalar>
    using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;

    template<typename Scalar>
    void sparsify(const std::vector<Matrix<Scalar>> &dense, std::vector<Sparse<Scalar>> &sparse,
                  const std::vector<int> &componentIndices, int sampleCount);

    template<typename Scalar>
    bool invert(const std::vector<int> &componentIndices,
                const std::vector<Sparse<Scalar>> &components, int sampleCount,
                const Vector<Scalar> &variance, Matrix<Scalar> &inverse, double &logdet);

    extern template void sparsify<float>(const std::vector<Matrix<float>> &,
        std::vector<Sparse<float>> &, const std::vector<int> &, int);
    extern template void sparsify<double>(const std::vector<Matrix<double>> &,
        std::vector<Sparse<double>> &, const std::vector<int> &, int);
    extern template bool invert<float>(const std::vector<int> &,
        const std::vector<Sparse<float>> &, int, const Vector<float> &, Matrix<float> &, double &);
    extern template bool invert<double>(const std::vector<int> &,
        const std::vector<Sparse<double>> &, int, const Vector<double> &, Matrix<double> &, double &);
}

#endif
