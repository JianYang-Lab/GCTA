#ifndef BIVARIATE_REML_H
#define BIVARIATE_REML_H

#include "infra/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <string>
#include <vector>

namespace BivariateREML {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    template<typename Scalar>
    using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
    template<typename Scalar>
    using Components = SparseComponentVector<Scalar>;

    // Variance-component positions for one genetic or residual covariance:
    // trait1[k] and trait2[k] are the two variances, covariance[k] their
    // covariance. There is one fewer genetic component than trait positions;
    // the final trait positions are the residual variances.
    struct CorrelationLayout {
        std::vector<int> trait1;
        std::vector<int> trait2;
        std::vector<int> covariance;
    };

    // Bends each 2x2 variance-covariance matrix whose smallest eigenvalue is
    // non-positive. The legacy note is emitted once per instantiation.
    template<typename Scalar>
    void constrainCorrelation(Vector<Scalar> &varcmp,
                              const CorrelationLayout &layout,
                              bool ignoreResidualCovariance,
                              double diagonalScale);

    // Computes genetic correlations and their variances from the genetic
    // variance components and the information matrix.
    template<typename Scalar>
    void calculateCorrelation(const Vector<Scalar> &varcmp,
                              const Matrix<Scalar> &information,
                              const CorrelationLayout &layout,
                              Vector<Scalar> &rg,
                              Vector<Scalar> &rgVariance,
                              std::vector<std::string> &rgNames);

    // Rebuilds the two variance components of each fixed genetic correlation
    // from the original components: each variance becomes its original value
    // plus half the original covariance scaled by the fixed correlation and
    // the trait variance ratio. reducedLayout selects those variances in the
    // covariance-reduced model, originalLayout the components to rebuild.
    template<typename Scalar>
    void updateFixedCorrelationComponents(
        const Vector<Scalar> &previousVariance,
        const CorrelationLayout &reducedLayout,
        const CorrelationLayout &originalLayout,
        const std::vector<double> &fixedCorrelationValues,
        const Components<Scalar> &originalComponents,
        Components<Scalar> &updatedComponents);

    template<typename Scalar>
    bool invertV(const Components<Scalar> &sparseComponents,
                 const std::vector<int> &componentIndices, int sampleCount,
                 const Vector<Scalar> &previousVariance,
                 Matrix<Scalar> &inverse, double &logdet, int &method);

    extern template bool invertV<float>(const Components<float> &,
        const std::vector<int> &, int, const Vector<float> &,
        Matrix<float> &, double &, int &);
    extern template bool invertV<double>(const Components<double> &,
        const std::vector<int> &, int, const Vector<double> &,
        Matrix<double> &, double &, int &);

    extern template void updateFixedCorrelationComponents<float>(
        const Vector<float> &, const CorrelationLayout &,
        const CorrelationLayout &, const std::vector<double> &,
        const Components<float> &, Components<float> &);
    extern template void updateFixedCorrelationComponents<double>(
        const Vector<double> &, const CorrelationLayout &,
        const CorrelationLayout &, const std::vector<double> &,
        const Components<double> &, Components<double> &);

    extern template void constrainCorrelation<float>(Vector<float> &,
        const CorrelationLayout &, bool, double);
    extern template void constrainCorrelation<double>(Vector<double> &,
        const CorrelationLayout &, bool, double);

    extern template void calculateCorrelation<float>(const Vector<float> &,
        const Matrix<float> &, const CorrelationLayout &, Vector<float> &,
        Vector<float> &, std::vector<std::string> &);
    extern template void calculateCorrelation<double>(const Vector<double> &,
        const Matrix<double> &, const CorrelationLayout &, Vector<double> &,
        Vector<double> &, std::vector<std::string> &);
}

#endif
