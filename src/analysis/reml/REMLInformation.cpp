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

template <typename Scalar>
double fisher_information_row(const reml_information::Matrix<Scalar>& left,
                              const reml_information::Matrix<Scalar>& right, Eigen::Index row);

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
            double* row_sums_data = row_sums.data();
            #pragma omp parallel for
            for (int k = 0; k < sample_count; k++) {
                row_sums_data[k] = fisher_information_row(products[i], products[j], k);
            }
            double value = 0.0;
            for (int k = 0; k < sample_count; k++) value += row_sums_data[k];
            information(i, j) = information(j, i) = static_cast<Scalar>(value);
        }
    }
}

// Reproduce the baseline build's SSE2 VectorXd sum. Eigen's linear vectorized
// redux accumulates two packets at a time: with a two-lane packet, indices 0
// and 1 modulo 4 share lane 0/1 and the second packet holds 2 and 3 modulo 4.
// An AVX2 build instead groups four-lane packets, which changes the trace by
// up to a few ULP; use the baseline grouping explicitly on every ISA.
double baseline_two_lane_sum(const Eigen::VectorXd& values) {
    const Eigen::Index size = values.size();
    if (size == 0) return 0.0;

    const Eigen::Index pair_end = (size / 2) * 2;
    if (pair_end == 0) return values[0];

    double lane0 = values[0];
    double lane1 = values[1];
    if (pair_end > 2) {
        double lane2 = values[2];
        double lane3 = values[3];
        const Eigen::Index quad_end = (size / 4) * 4;
        for (Eigen::Index index = 4; index < quad_end; index += 4) {
            lane0 += values[index];
            lane1 += values[index + 1];
            lane2 += values[index + 2];
            lane3 += values[index + 3];
        }
        lane0 += lane2;
        lane1 += lane3;
        if (pair_end > quad_end) {
            lane0 += values[quad_end];
            lane1 += values[quad_end + 1];
        }
    }

    double trace = lane0 + lane1;
    for (Eigen::Index index = pair_end; index < size; index++) {
        trace += values[index];
    }
    return trace;
}

// Keep the per-column accumulation unfused. The pinned baseline has no FMA,
// and a fused multiply-add changes the sparse trace by a ULP, which AI-REML
// amplifies near a variance boundary. The helper is not inlined so the
// contraction setting survives the caller's OpenMP outlined function.
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#endif
template <typename Scalar>
__attribute__((noinline)) double sparse_trace_column(
    const reml_information::Matrix<Scalar>& projection,
    const reml_information::Sparse<Scalar>& component, int column) {
    double value = 0.0;
    for (typename reml_information::Sparse<Scalar>::InnerIterator it(component, column); it; ++it) {
        value += static_cast<double>(projection(it.col(), it.row()) * it.value());
    }
    return value;
}

template <typename Scalar>
__attribute__((noinline)) double fisher_information_row(
    const reml_information::Matrix<Scalar>& left,
    const reml_information::Matrix<Scalar>& right, Eigen::Index row) {
    double value = 0.0;
    for (Eigen::Index column = 0; column < left.cols(); column++) {
        value += static_cast<double>(left(row, column) * right(column, row));
    }
    return value;
}
#if defined(__clang__)
#pragma STDC FP_CONTRACT DEFAULT
#elif defined(__GNUC__)
#pragma GCC pop_options
#endif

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
            values(k) = sparse_trace_column(projection, component, k);
        }
        traces[i] = static_cast<Scalar>(baseline_two_lane_sum(values));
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
