#include "analysis/reml/REMLInformation.h"

#include "infra/matrix_inverse.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cstddef>
#include <type_traits>
#include <vector>

namespace {

// SquareMatrixInverse uses double-precision LAPACK entry points. Promote the
// float instantiation so the same inversion engine serves both precisions.
template <typename Scalar>
bool invertSquare(REMLInformation::Matrix<Scalar>& matrix, int method) {
    double logdet = 0.0;
    int rank = 0;
    INVmethod inverseMethod = (method == 0) ? INVmethod::INV_LLT : static_cast<INVmethod>(method);
    if constexpr (std::is_same<Scalar, double>::value) {
        return SquareMatrixInverse(matrix, logdet, rank, inverseMethod);
    } else {
        REMLInformation::Matrix<double> promoted = matrix.template cast<double>();
        const bool success = SquareMatrixInverse(promoted, logdet, rank, inverseMethod);
        matrix = promoted.template cast<Scalar>();
        return success;
    }
}

template <typename Scalar, typename Components>
void fisherInformationImpl(const REMLInformation::Matrix<Scalar>& projection,
                           const Components& components,
                           const std::vector<int>& componentIndices,
                           REMLInformation::Matrix<Scalar>& information) {
    const auto sampleCount = static_cast<int>(projection.cols());
    const auto componentCount = static_cast<int>(componentIndices.size());

    information.resize(componentCount, componentCount);
    std::vector<REMLInformation::Matrix<Scalar>> products(componentCount);
    for (int i = 0; i < componentCount; i++) {
        products[i].resize(sampleCount, sampleCount);
        products[i] = projection * components[componentIndices[i]];
    }

    std::vector<double> row_sums(static_cast<size_t>(sampleCount));
    for (int i = 0; i < componentCount; i++) {
        for (int j = 0; j <= i; j++) {
            std::fill(row_sums.begin(), row_sums.end(), 0.0);
            double* row_sums_data = row_sums.data();
            #pragma omp parallel for
            for (int k = 0; k < sampleCount; k++) {
                for (int columnIndex = 0; columnIndex < sampleCount; columnIndex++) {
                    row_sums_data[k] += static_cast<double>(products[i](k, columnIndex) * products[j](columnIndex, k));
                }
            }
            double value = 0.0;
            for (int k = 0; k < sampleCount; k++) value += row_sums_data[k];
            information(i, j) = information(j, i) = static_cast<Scalar>(value);
        }
    }
}

} // namespace

template <typename Scalar>
bool REMLInformation::invert(Matrix<Scalar>& matrix, int method) {
    return invertSquare(matrix, method);
}

template <typename Scalar>
void REMLInformation::traceProducts(const Matrix<Scalar>& projection,
                                    const std::vector<Matrix<Scalar>>& components,
                                    const std::vector<int>& componentIndices,
                                    Vector<Scalar>& traces) {
    const auto sampleCount = static_cast<int>(projection.cols());
    traces.resize(static_cast<int>(componentIndices.size()));
    std::vector<double> row_sums(static_cast<size_t>(sampleCount));
    for (int i = 0; i < static_cast<int>(componentIndices.size()); i++) {
        const Matrix<Scalar>& component = components[componentIndices[i]];
        std::fill(row_sums.begin(), row_sums.end(), 0.0);
        double* row_sums_data = row_sums.data();
        #pragma omp parallel for
        for (int rowIndex = 0; rowIndex < sampleCount; rowIndex++) {
            for (int k = 0; k < sampleCount; k++) {
                row_sums_data[rowIndex] += static_cast<double>(projection(k, rowIndex) * component(k, rowIndex));
            }
        }
        double trace = 0.0;
        for (int k = 0; k < sampleCount; k++) trace += row_sums_data[k];
        traces[i] = static_cast<Scalar>(trace);
    }
}

template <typename Scalar>
void REMLInformation::traceProducts(const Matrix<Scalar>& projection,
                                    const Components<Scalar>& components,
                                    const std::vector<int>& componentIndices,
                                    Vector<Scalar>& traces) {
    traces.resize(static_cast<int>(componentIndices.size()));
    for (int i = 0; i < static_cast<int>(componentIndices.size()); i++) {
        const Sparse<Scalar>& component = components[componentIndices[i]];
        const auto outerSize = static_cast<int>(component.outerSize());
        Eigen::VectorXd values(outerSize);
        values.setZero(outerSize);
        #pragma omp parallel for
        for (int k = 0; k < outerSize; k++) {
            for (typename Sparse<Scalar>::InnerIterator it(component, k); it; ++it) {
                values(k) += static_cast<double>(projection(it.col(), it.row()) * it.value());
            }
        }
        traces[i] = static_cast<Scalar>(values.sum());
        values.resize(0);
    }
}

template <typename Scalar>
void REMLInformation::fisherInformation(const Matrix<Scalar>& projection,
                                        const std::vector<Matrix<Scalar>>& components,
                                        const std::vector<int>& componentIndices,
                                        Matrix<Scalar>& information) {
    fisherInformationImpl(projection, components, componentIndices, information);
}

template <typename Scalar>
void REMLInformation::fisherInformation(const Matrix<Scalar>& projection,
                                        const Components<Scalar>& components,
                                        const std::vector<int>& componentIndices,
                                        Matrix<Scalar>& information) {
    fisherInformationImpl(projection, components, componentIndices, information);
}

template bool REMLInformation::invert<float>(Matrix<float>&, int);
template bool REMLInformation::invert<double>(Matrix<double>&, int);

template void REMLInformation::traceProducts<float>(const Matrix<float>&,
                                                    const std::vector<Matrix<float>>&, const std::vector<int>&, Vector<float>&);
template void REMLInformation::traceProducts<double>(const Matrix<double>&,
                                                     const std::vector<Matrix<double>>&, const std::vector<int>&, Vector<double>&);

template void REMLInformation::traceProducts<float>(const Matrix<float>&,
                                                    const Components<float>&, const std::vector<int>&, Vector<float>&);
template void REMLInformation::traceProducts<double>(const Matrix<double>&,
                                                     const Components<double>&, const std::vector<int>&, Vector<double>&);

template void REMLInformation::fisherInformation<float>(const Matrix<float>&,
                                                        const std::vector<Matrix<float>>&, const std::vector<int>&, Matrix<float>&);
template void REMLInformation::fisherInformation<double>(const Matrix<double>&,
                                                         const std::vector<Matrix<double>>&, const std::vector<int>&, Matrix<double>&);

template void REMLInformation::fisherInformation<float>(const Matrix<float>&,
                                                        const Components<float>&, const std::vector<int>&, Matrix<float>&);
template void REMLInformation::fisherInformation<double>(const Matrix<double>&,
                                                         const Components<double>&, const std::vector<int>&, Matrix<double>&);
