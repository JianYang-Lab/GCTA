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
bool invert_square(reml_information::Matrix<Scalar>& matrix, int method) {
    double logdet = 0.0;
    int rank = 0;
    INVmethod inverse_method = (method == 0) ? INVmethod::InvLlt : static_cast<INVmethod>(method);
    if constexpr (std::is_same<Scalar, double>::value) {
        return square_matrix_inverse(matrix, logdet, rank, inverse_method);
    } else {
        reml_information::Matrix<double> promoted = matrix.template cast<double>();
        const bool success = square_matrix_inverse(promoted, logdet, rank, inverse_method);
        matrix = promoted.template cast<Scalar>();
        return success;
    }
}

template <typename Scalar, typename Components>
void fisher_information_impl(const reml_information::Matrix<Scalar>& projection,
                             const Components& components,
                             const std::vector<int>& component_indices,
                             reml_information::Matrix<Scalar>& information) {
    const auto sample_count = static_cast<int>(projection.cols());
    const auto component_count = static_cast<int>(component_indices.size());

    information.resize(component_count, component_count);
    std::vector<reml_information::Matrix<Scalar>> products(component_count);
    for (int i = 0; i < component_count; i++) {
        products[i].resize(sample_count, sample_count);
        products[i] = projection * components[component_indices[i]];
    }

    std::vector<double> row_sums(static_cast<size_t>(sample_count));
    for (int i = 0; i < component_count; i++) {
        for (int j = 0; j <= i; j++) {
            std::fill(row_sums.begin(), row_sums.end(), 0.0);
            double* row_sums_data = row_sums.data();
            #pragma omp parallel for
            for (int k = 0; k < sample_count; k++) {
                for (int column_index = 0; column_index < sample_count; column_index++) {
                    row_sums_data[k] += static_cast<double>(products[i](k, column_index) * products[j](column_index, k));
                }
            }
            double value = 0.0;
            for (int k = 0; k < sample_count; k++) value += row_sums_data[k];
            information(i, j) = information(j, i) = static_cast<Scalar>(value);
        }
    }
}

} // namespace

template <typename Scalar>
bool reml_information::invert(Matrix<Scalar>& matrix, int method) {
    return invert_square(matrix, method);
}

template <typename Scalar>
void reml_information::trace_products(const Matrix<Scalar>& projection,
                                      const std::vector<Matrix<Scalar>>& components,
                                      const std::vector<int>& component_indices,
                                      Vector<Scalar>& traces) {
    const auto sample_count = static_cast<int>(projection.cols());
    traces.resize(static_cast<int>(component_indices.size()));
    std::vector<double> row_sums(static_cast<size_t>(sample_count));
    for (std::size_t i = 0; i < component_indices.size(); i++) {
        const Matrix<Scalar>& component = components[component_indices[i]];
        std::fill(row_sums.begin(), row_sums.end(), 0.0);
        double* row_sums_data = row_sums.data();
        #pragma omp parallel for
        for (int row_index = 0; row_index < sample_count; row_index++) {
            for (int k = 0; k < sample_count; k++) {
                row_sums_data[row_index] += static_cast<double>(projection(k, row_index) * component(k, row_index));
            }
        }
        double trace = 0.0;
        for (int k = 0; k < sample_count; k++) trace += row_sums_data[k];
        traces[i] = static_cast<Scalar>(trace);
    }
}

template <typename Scalar>
void reml_information::trace_products(const Matrix<Scalar>& projection,
                                      const Components<Scalar>& components,
                                      const std::vector<int>& component_indices,
                                      Vector<Scalar>& traces) {
    traces.resize(static_cast<int>(component_indices.size()));
    for (std::size_t i = 0; i < component_indices.size(); i++) {
        const Sparse<Scalar>& component = components[component_indices[i]];
        const auto outer_size = static_cast<int>(component.outerSize());
        Eigen::VectorXd values(outer_size);
        values.setZero(outer_size);
        #pragma omp parallel for
        for (int k = 0; k < outer_size; k++) {
            for (typename Sparse<Scalar>::InnerIterator it(component, k); it; ++it) {
                values(k) += static_cast<double>(projection(it.col(), it.row()) * it.value());
            }
        }
        traces[i] = static_cast<Scalar>(values.sum());
        values.resize(0);
    }
}

template <typename Scalar>
void reml_information::fisher_information(const Matrix<Scalar>& projection,
                                          const std::vector<Matrix<Scalar>>& components,
                                          const std::vector<int>& component_indices,
                                          Matrix<Scalar>& information) {
    fisher_information_impl(projection, components, component_indices, information);
}

template <typename Scalar>
void reml_information::fisher_information(const Matrix<Scalar>& projection,
                                          const Components<Scalar>& components,
                                          const std::vector<int>& component_indices,
                                          Matrix<Scalar>& information) {
    fisher_information_impl(projection, components, component_indices, information);
}

template bool reml_information::invert<float>(Matrix<float>&, int);
template bool reml_information::invert<double>(Matrix<double>&, int);

template void reml_information::trace_products<float>(const Matrix<float>&,
                                                      const std::vector<Matrix<float>>&, const std::vector<int>&, Vector<float>&);
template void reml_information::trace_products<double>(const Matrix<double>&,
                                                       const std::vector<Matrix<double>>&, const std::vector<int>&, Vector<double>&);

template void reml_information::trace_products<float>(const Matrix<float>&,
                                                      const Components<float>&, const std::vector<int>&, Vector<float>&);
template void reml_information::trace_products<double>(const Matrix<double>&,
                                                       const Components<double>&, const std::vector<int>&, Vector<double>&);

template void reml_information::fisher_information<float>(const Matrix<float>&,
                                                          const std::vector<Matrix<float>>&, const std::vector<int>&, Matrix<float>&);
template void reml_information::fisher_information<double>(const Matrix<double>&,
                                                           const std::vector<Matrix<double>>&, const std::vector<int>&, Matrix<double>&);

template void reml_information::fisher_information<float>(const Matrix<float>&,
                                                          const Components<float>&, const std::vector<int>&, Matrix<float>&);
template void reml_information::fisher_information<double>(const Matrix<double>&,
                                                           const Components<double>&, const std::vector<int>&, Matrix<double>&);
