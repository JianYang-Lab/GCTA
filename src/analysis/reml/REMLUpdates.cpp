// Must precede Eigen so that products use the same MKL backend as the legacy
// translation units that included gcta.h.
#include "infra/numeric_backend.h"

#include "analysis/reml/REMLUpdates.h"

#include "analysis/reml/REMLInformation.h"

#include <Eigen/Dense>

#include <type_traits>
#include <vector>

namespace {

// Reproduce the baseline build's SSE2 dot reduction: two packets unrolled at a
// time, with indices 0/1 modulo 4 in the first packet's lanes and 2/3 in the
// second. An AVX2 build groups four-lane packets, so the same products sum in
// a different order. The helper is not inlined and does not contract the
// multiply-add, keeping the baseline value on every ISA.
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#endif
__attribute__((noinline)) double baseline_two_lane_dot(
    const double* left, const double* right, Eigen::Index size) {
    if (size == 0) return 0.0;
    const Eigen::Index pair_end = (size / 2) * 2;
    if (pair_end == 0) return left[0] * right[0];

    double lane0 = left[0] * right[0];
    double lane1 = left[1] * right[1];
    if (pair_end > 2) {
        double lane2 = left[2] * right[2];
        double lane3 = left[3] * right[3];
        const Eigen::Index quad_end = (size / 4) * 4;
        for (Eigen::Index index = 4; index < quad_end; index += 4) {
            lane0 += left[index] * right[index];
            lane1 += left[index + 1] * right[index + 1];
            lane2 += left[index + 2] * right[index + 2];
            lane3 += left[index + 3] * right[index + 3];
        }
        lane0 += lane2;
        lane1 += lane3;
        if (pair_end > quad_end) {
            lane0 += left[quad_end] * right[quad_end];
            lane1 += left[quad_end + 1] * right[quad_end + 1];
        }
    }

    double dot = lane0 + lane1;
    for (Eigen::Index index = pair_end; index < size; index++) {
        dot += left[index] * right[index];
    }
    return dot;
}

// Eigen contracts the sparse column-product accumulation to FMA on AVX2. Keep
// the baseline's separate multiply and add in the same column and nonzero order.
template <typename Scalar>
__attribute__((noinline)) reml_updates::Vector<Scalar> sparse_vector_product(
    const reml_updates::Sparse<Scalar>& component,
    const reml_updates::Vector<Scalar>& vector) {
    reml_updates::Vector<Scalar> result = reml_updates::Vector<Scalar>::Zero(component.rows());
    for (Eigen::Index column = 0; column < component.outerSize(); column++) {
        for (typename reml_updates::Sparse<Scalar>::InnerIterator it(component, column); it; ++it) {
            result(it.row()) += it.value() * vector(it.col());
        }
    }
    return result;
}
#if defined(__clang__)
#pragma STDC FP_CONTRACT DEFAULT
#elif defined(__GNUC__)
#pragma GCC pop_options
#endif

template <typename Scalar, typename Components>
void expectation_maximization_impl(const reml_updates::Matrix<Scalar>& projection,
                                   const reml_updates::Vector<Scalar>& phenotype,
                                   const Components& components,
                                   const std::vector<int>& component_indices,
                                   const reml_updates::Vector<Scalar>& previous_variance,
                                   int sample_count,
                                   reml_updates::Vector<Scalar>& py,
                                   reml_updates::Vector<Scalar>& updated) {
    const auto component_count = static_cast<int>(component_indices.size());
    reml_updates::Vector<Scalar> traces;
    reml_information::trace_products(projection, components, component_indices, traces);

    py = projection * phenotype;
    reml_updates::Vector<Scalar> scores(component_count);
    updated.resize(component_count);
    #pragma omp parallel for
    for (int i = 0; i < component_count; i++) {
        const numeric_backend::ScopedSingleThreadBlas blas_guard;
        if constexpr (std::is_same<Scalar, double>::value) {
            const Eigen::Matrix<double, 1, Eigen::Dynamic> weighted =
                py.transpose() * components[component_indices[i]];
            scores(i) = baseline_two_lane_dot(weighted.data(), py.data(), py.size());
        } else {
            scores(i) = (py.transpose() * components[component_indices[i]] * py)(0, 0);
        }
        updated(i) = previous_variance(i) - previous_variance(i) * previous_variance(i) * (traces(i) - scores(i)) / sample_count;
    }
}

template <typename Scalar, typename Components>
bool average_information_impl(const reml_updates::Matrix<Scalar>& projection,
                              const reml_updates::Vector<Scalar>& phenotype,
                              const Components& components,
                              const std::vector<int>& component_indices,
                              const reml_updates::Vector<Scalar>& previous_variance,
                              double dlog_l,
                              int inverse_method,
                              reml_updates::Matrix<Scalar>& hi,
                              reml_updates::Vector<Scalar>& py,
                              reml_updates::Vector<Scalar>& updated) {
    const auto sample_count = static_cast<int>(projection.cols());
    const auto component_count = static_cast<int>(component_indices.size());
    py = projection * phenotype;

    reml_updates::Matrix<Scalar> a_py(sample_count, component_count);
    #pragma omp parallel for
    for (int i = 0; i < component_count; i++) {
        const numeric_backend::ScopedSingleThreadBlas blas_guard;
        if constexpr (std::is_same<Components, reml_updates::Components<Scalar>>::value) {
            a_py.col(i) = sparse_vector_product(components[component_indices[i]], py);
        } else {
            a_py.col(i) = components[component_indices[i]] * py;
        }
    }

    reml_updates::Vector<Scalar> scores(component_count);
    hi.resize(component_count, component_count);
    #pragma omp parallel for
    for (int i = 0; i < component_count; i++) {
        const numeric_backend::ScopedSingleThreadBlas blas_guard;
        if constexpr (std::is_same<Scalar, double>::value &&
                      std::is_same<Components, reml_updates::Components<Scalar>>::value) {
            scores(i) = baseline_two_lane_dot(py.data(), a_py.col(i).data(), py.size());
        } else {
            scores(i) = (py.transpose() * a_py.col(i))(0, 0);
        }
        reml_updates::Vector<Scalar> cvec = projection * a_py.col(i);
        if constexpr (std::is_same<Scalar, double>::value &&
                      std::is_same<Components, reml_updates::Components<Scalar>>::value) {
            hi(i, i) = baseline_two_lane_dot(a_py.col(i).data(), cvec.data(), cvec.size());
        } else {
            hi(i, i) = (a_py.col(i).transpose() * cvec)(0, 0);
        }
        for (int j = 0; j < i; j++) {
            if constexpr (std::is_same<Scalar, double>::value &&
                          std::is_same<Components, reml_updates::Components<Scalar>>::value) {
                hi(j, i) = hi(i, j) = baseline_two_lane_dot(a_py.col(j).data(), cvec.data(), cvec.size());
            } else {
                hi(j, i) = hi(i, j) = (a_py.col(j).transpose() * cvec)(0, 0);
            }
        }
    }
    hi = static_cast<Scalar>(0.5) * hi;

    reml_updates::Vector<Scalar> traces;
    reml_information::trace_products(projection, components, component_indices, traces);
    scores = -static_cast<Scalar>(0.5) * (traces - scores);

    if (!reml_information::invert(hi, inverse_method)) return false;

    const Scalar step = (dlog_l > 1.0) ? static_cast<Scalar>(0.316)
                                       : static_cast<Scalar>(1.0);
    reml_updates::Vector<Scalar> delta = hi * scores;
    updated = previous_variance + step * delta;
    return true;
}

template <typename Scalar, typename Components>
void fisher_scoring_impl(const reml_updates::Matrix<Scalar>& projection,
                         const reml_updates::Vector<Scalar>& phenotype,
                         const Components& components,
                         const std::vector<int>& component_indices,
                         const reml_updates::Matrix<Scalar>& inverse_information,
                         reml_updates::Vector<Scalar>& py,
                         reml_updates::Vector<Scalar>& updated) {
    const auto component_count = static_cast<int>(component_indices.size());
    py = projection * phenotype;

    reml_updates::Vector<Scalar> score_vector(component_count);
    for (int i = 0; i < component_count; i++) {
        score_vector(i) = (py.transpose() * components[component_indices[i]] * py)(0, 0);
    }
    updated = inverse_information * score_vector;
}

} // namespace

template <typename Scalar>
void reml_updates::expectation_maximization(const Matrix<Scalar>& projection,
                                            const Vector<Scalar>& phenotype,
                                            const std::vector<Matrix<Scalar>>& components,
                                            const std::vector<int>& component_indices,
                                            const Vector<Scalar>& previous_variance,
                                            int sample_count,
                                            Vector<Scalar>& py,
                                            Vector<Scalar>& updated) {
    expectation_maximization_impl(projection, phenotype, components, component_indices,
                                  previous_variance, sample_count, py, updated);
}

template <typename Scalar>
void reml_updates::expectation_maximization(const Matrix<Scalar>& projection,
                                            const Vector<Scalar>& phenotype,
                                            const Components<Scalar>& components,
                                            const std::vector<int>& component_indices,
                                            const Vector<Scalar>& previous_variance,
                                            int sample_count,
                                            Vector<Scalar>& py,
                                            Vector<Scalar>& updated) {
    expectation_maximization_impl(projection, phenotype, components, component_indices,
                                  previous_variance, sample_count, py, updated);
}

template <typename Scalar>
bool reml_updates::average_information(const Matrix<Scalar>& projection,
                                       const Vector<Scalar>& phenotype,
                                       const std::vector<Matrix<Scalar>>& components,
                                       const std::vector<int>& component_indices,
                                       const Vector<Scalar>& previous_variance,
                                       double dlog_l,
                                       int inverse_method,
                                       Matrix<Scalar>& hi,
                                       Vector<Scalar>& py,
                                       Vector<Scalar>& updated) {
    return average_information_impl(projection, phenotype, components, component_indices,
                                    previous_variance, dlog_l, inverse_method, hi, py, updated);
}

template <typename Scalar>
bool reml_updates::average_information(const Matrix<Scalar>& projection,
                                       const Vector<Scalar>& phenotype,
                                       const Components<Scalar>& components,
                                       const std::vector<int>& component_indices,
                                       const Vector<Scalar>& previous_variance,
                                       double dlog_l,
                                       int inverse_method,
                                       Matrix<Scalar>& hi,
                                       Vector<Scalar>& py,
                                       Vector<Scalar>& updated) {
    return average_information_impl(projection, phenotype, components, component_indices,
                                    previous_variance, dlog_l, inverse_method, hi, py, updated);
}

template <typename Scalar>
void reml_updates::fisher_scoring(const Matrix<Scalar>& projection,
                                  const Vector<Scalar>& phenotype,
                                  const std::vector<Matrix<Scalar>>& components,
                                  const std::vector<int>& component_indices,
                                  const Matrix<Scalar>& inverse_information,
                                  Vector<Scalar>& py,
                                  Vector<Scalar>& updated) {
    fisher_scoring_impl(projection, phenotype, components, component_indices,
                        inverse_information, py, updated);
}

template <typename Scalar>
void reml_updates::fisher_scoring(const Matrix<Scalar>& projection,
                                  const Vector<Scalar>& phenotype,
                                  const Components<Scalar>& components,
                                  const std::vector<int>& component_indices,
                                  const Matrix<Scalar>& inverse_information,
                                  Vector<Scalar>& py,
                                  Vector<Scalar>& updated) {
    fisher_scoring_impl(projection, phenotype, components, component_indices,
                        inverse_information, py, updated);
}

template void reml_updates::expectation_maximization<float>(const Matrix<float>&,
                                                            const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                                            const Vector<float>&, int, Vector<float>&, Vector<float>&);
template void reml_updates::expectation_maximization<double>(const Matrix<double>&,
                                                             const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                                             const Vector<double>&, int, Vector<double>&, Vector<double>&);

template void reml_updates::expectation_maximization<float>(const Matrix<float>&,
                                                            const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                                            const Vector<float>&, int, Vector<float>&, Vector<float>&);
template void reml_updates::expectation_maximization<double>(const Matrix<double>&,
                                                             const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                                             const Vector<double>&, int, Vector<double>&, Vector<double>&);

template bool reml_updates::average_information<float>(const Matrix<float>&,
                                                       const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                                       const Vector<float>&, double, int, Matrix<float>&, Vector<float>&, Vector<float>&);
template bool reml_updates::average_information<double>(const Matrix<double>&,
                                                        const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                                        const Vector<double>&, double, int, Matrix<double>&, Vector<double>&, Vector<double>&);

template bool reml_updates::average_information<float>(const Matrix<float>&,
                                                       const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                                       const Vector<float>&, double, int, Matrix<float>&, Vector<float>&, Vector<float>&);
template bool reml_updates::average_information<double>(const Matrix<double>&,
                                                        const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                                        const Vector<double>&, double, int, Matrix<double>&, Vector<double>&, Vector<double>&);

template void reml_updates::fisher_scoring<float>(const Matrix<float>&,
                                                  const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                                  const Matrix<float>&, Vector<float>&, Vector<float>&);
template void reml_updates::fisher_scoring<double>(const Matrix<double>&,
                                                   const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                                   const Matrix<double>&, Vector<double>&, Vector<double>&);

template void reml_updates::fisher_scoring<float>(const Matrix<float>&,
                                                  const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                                  const Matrix<float>&, Vector<float>&, Vector<float>&);
template void reml_updates::fisher_scoring<double>(const Matrix<double>&,
                                                   const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                                   const Matrix<double>&, Vector<double>&, Vector<double>&);
