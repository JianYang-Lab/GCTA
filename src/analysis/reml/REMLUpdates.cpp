// Must precede Eigen so that products use the same MKL backend as the legacy
// translation units that included gcta.h.
#include "infra/numeric_backend.h"

#include "analysis/reml/REMLUpdates.h"

#include "analysis/reml/REMLInformation.h"

#include <Eigen/Dense>

#include <vector>

namespace {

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
        scores(i) = (py.transpose() * components[component_indices[i]] * py)(0, 0);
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
        a_py.col(i) = components[component_indices[i]] * py;
    }

    reml_updates::Vector<Scalar> scores(component_count);
    hi.resize(component_count, component_count);
    #pragma omp parallel for
    for (int i = 0; i < component_count; i++) {
        const numeric_backend::ScopedSingleThreadBlas blas_guard;
        scores(i) = (py.transpose() * a_py.col(i))(0, 0);
        reml_updates::Vector<Scalar> cvec = projection * a_py.col(i);
        hi(i, i) = (a_py.col(i).transpose() * cvec)(0, 0);
        for (int j = 0; j < i; j++) {
            hi(j, i) = hi(i, j) = (a_py.col(j).transpose() * cvec)(0, 0);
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
