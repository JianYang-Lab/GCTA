#include "infra/fortran_blas.h"

#include "analysis/reml/BivariateREML.h"

#include "analysis/reml/REMLBending.h"
#include "analysis/reml/REMLInversion.h"

#include "infra/Logger.h"

#include "linalg/DenseSolvers.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

template <typename Scalar>
bool comput_inverse_logdet_ldlt(bivariate_reml::Matrix<Scalar>& matrix, double& logdet) {
    uint64_t dimension = matrix.cols();
    auto* matrix_mkl = new double[dimension * dimension];

    #pragma omp parallel for
    for (uint64_t j = 0; j < dimension; j++) {
        for (uint64_t i = 0; i < dimension; i++) {
            matrix_mkl[i * dimension + j] = matrix(i, j);
        }
    }

    // MKL's Cholesky decomposition
    int info = 0, int_n = (int)dimension;
    char uplo = 'L';
    numeric_backend::potrf(&uplo, &int_n, matrix_mkl, &int_n, &info);
    if (info < 0) {
        LOGGER.e(0, "Cholesky decomposition failed. Invalid values found in the matrix.\n");
    } else if (info > 0) {
        delete[] matrix_mkl;
        return false;
    } else {
        logdet = 0.0;
        for (uint64_t i = 0; i < dimension; i++) {
            double diagonal_value = matrix_mkl[i * dimension + i];
            logdet += log(diagonal_value * diagonal_value);
        }

        // Calculate V inverse
        numeric_backend::potri(&uplo, &int_n, matrix_mkl, &int_n, &info);
        if (info < 0) {
            LOGGER.e(0, "invalid values found in the variance-covariance (V) matrix.\n");
        } else if (info > 0) {
            delete[] matrix_mkl;
            return false;
        } else {
            #pragma omp parallel for
            for (uint64_t j = 0; j < dimension; j++) {
                for (uint64_t i = 0; i <= j; i++) matrix(i, j) = matrix(j, i) = matrix_mkl[i * dimension + j];
            }
        }
    }

    delete[] matrix_mkl;

    return true;
}

template <typename Scalar>
bool comput_inverse_logdet_lu(bivariate_reml::Matrix<Scalar>& matrix, double& logdet) {
    unsigned long dimension = matrix.cols();
    auto* matrix_mkl = new double[dimension * dimension];

    #pragma omp parallel for
    for (uint64_t i = 0; i < dimension; i++) {
        for (uint64_t j = 0; j < dimension; j++) {
            matrix_mkl[i * dimension + j] = matrix(i, j);
        }
    }

    int lapack_dimension = (int)dimension;
    auto* ipiv = new int[dimension + 1];
    int lwork = lapack_dimension * lapack_dimension;
    auto* work = new double[dimension * dimension];
    int info;
    numeric_backend::getrf(&lapack_dimension, &lapack_dimension, matrix_mkl, &lapack_dimension, ipiv, &info);
    if (info < 0) LOGGER.e(0, "LU decomposition failed. Invalid values found in the matrix.\n");
    else if (info > 0) {
        delete[] matrix_mkl;
        delete[] ipiv;
        delete[] work;
        return false;
    } else {
        logdet = 0.0;
        for (uint64_t i = 0; i < dimension; i++) {
            double diagonal_value = matrix_mkl[i * dimension + i];
            logdet += log(fabs(diagonal_value));
        }

        // Calculate V inverse
        numeric_backend::getri(&lapack_dimension, matrix_mkl, &lapack_dimension, ipiv, work, &lwork, &info);
        if (info < 0) {
            LOGGER.e(0, "invalid values found in the variance-covariance (V) matrix.\n");
        } else if (info > 0) {
            delete[] matrix_mkl;
            delete[] ipiv;
            delete[] work;
            return false;
        } else {
            #pragma omp parallel for
            for (uint64_t j = 0; j < dimension; j++) {
                for (uint64_t i = 0; i <= j; i++) matrix(i, j) = matrix(j, i) = matrix_mkl[i * dimension + j];
            }
        }
    }

    delete[] matrix_mkl;
    delete[] ipiv;
    delete[] work;

    return true;
}

} // namespace

bivariate_reml::ComponentPlan bivariate_reml::make_component_plan(
    int genetic_component_count, int n1, int n2, bool ignore_ce) {
    ComponentPlan plan;
    plan.n1_ = n1;
    plan.n2_ = n2;

    const int genetic_count = 3 * genetic_component_count;
    for (int k = 0; k < genetic_component_count; k++) {
        const int pos = 3 * k;
        plan.correlation_.trait1_.push_back(pos);
        plan.correlation_.trait2_.push_back(pos + 1);
        plan.correlation_.covariance_.push_back(pos + 2);
    }
    plan.correlation_.trait1_.push_back(genetic_count);
    plan.correlation_.trait2_.push_back(genetic_count + 1);
    if (!ignore_ce) plan.correlation_.covariance_.push_back(genetic_count + 2);

    const int component_count = genetic_count + (ignore_ce ? 2 : 3);
    plan.component_indices_.resize(component_count);
    for (int i = 0; i < component_count; i++) {
        plan.component_indices_[i] = i;
    }

    for (int k = 0; k < genetic_component_count; k++) {
        plan.reserve_.emplace_back(n1, 0);
        plan.reserve_.emplace_back(0, n2);
        plan.reserve_.emplace_back(n2, n1);
    }
    plan.reserve_.emplace_back(1, 0);
    plan.reserve_.emplace_back(0, 1);
    if (!ignore_ce) plan.reserve_.emplace_back(n2, n1);

    return plan;
}

template <typename Scalar>
void bivariate_reml::reserve_components(Components<Scalar>& components,
                                        const ComponentPlan& plan) {
    const int size = plan.n1_ + plan.n2_;
    const auto component_count = static_cast<int>(plan.component_indices_.size());
    components.resize(component_count, Sparse<Scalar>(size, size));

    std::vector<int> capacity(size);
    for (int i = 0; i < component_count; i++) {
        std::fill(capacity.begin(), capacity.begin() + plan.n1_,
                  plan.reserve_[i].first);
        std::fill(capacity.begin() + plan.n1_, capacity.end(),
                  plan.reserve_[i].second);
        components[i].reserve(capacity);
    }
}

template <typename Scalar>
void bivariate_reml::constrain_correlation(Vector<Scalar>& varcmp,
                                           const CorrelationLayout& layout,
                                           bool ignore_residual_covariance,
                                           double diagonal_scale,
                                           bool& note_emitted) {
    const auto covariance_count = static_cast<int>(layout.covariance_.size());
    int variance_offset = static_cast<int>(layout.trait1_.size()) - covariance_count;
    if (ignore_residual_covariance) variance_offset--;

    for (int c_pos = covariance_count - 1; c_pos >= 0; c_pos--) {
        const int v_pos = c_pos + variance_offset;
        Matrix<Scalar> covariance_matrix(2, 2);
        covariance_matrix(0, 0) = varcmp[layout.trait1_[v_pos]];
        covariance_matrix(1, 1) = varcmp[layout.trait2_[v_pos]];
        covariance_matrix(0, 1) = covariance_matrix(1, 0) = varcmp[layout.covariance_[c_pos]];

        Eigen::SelfAdjointEigenSolver<Matrix<Scalar>> eigensolver(covariance_matrix);
        Vector<Scalar> eval = eigensolver.eigenvalues();
        if (eval.minCoeff() <= static_cast<Scalar>(0.0)) {
            if (!note_emitted) {
                LOGGER << "Note: to constrain the correlation being from -1 to 1, a genetic (or residual) variance-covariance matrix is bended to be positive definite. In this case, the SE is unreliable." << std::endl;
                note_emitted = true;
            }
            reml_bending::bend_eigenvalues(eval, diagonal_scale);
            covariance_matrix = eigensolver.eigenvectors() * eval.asDiagonal() *
                                eigensolver.eigenvectors().transpose();
            varcmp[layout.trait1_[v_pos]] = covariance_matrix(0, 0);
            varcmp[layout.trait2_[v_pos]] = covariance_matrix(1, 1);
            varcmp[layout.covariance_[c_pos]] = covariance_matrix(0, 1);
        }
    }
}

template <typename Scalar>
void bivariate_reml::calculate_correlation(const Vector<Scalar>& varcmp,
                                           const Matrix<Scalar>& information,
                                           const CorrelationLayout& layout,
                                           Vector<Scalar>& rg,
                                           Vector<Scalar>& rg_variance,
                                           std::vector<std::string>& rg_names) {
    const int component_count = static_cast<int>(layout.trait1_.size()) - 1;
    rg = Vector<Scalar>::Zero(component_count);
    rg_variance = rg;

    for (int i = 0; i < component_count; i++) {
        const double v1 = varcmp[layout.trait1_[i]];
        const double v2 = varcmp[layout.trait2_[i]];
        const double covariance_value = varcmp[layout.covariance_[i]];
        const double var_v1 = information(layout.trait1_[i], layout.trait1_[i]);
        const double var_v2 = information(layout.trait2_[i], layout.trait2_[i]);
        const double var_c = information(layout.covariance_[i], layout.covariance_[i]);
        const double cov_v1_v2 = information(layout.trait1_[i], layout.trait2_[i]);
        const double cov_v1_c = information(layout.trait1_[i], layout.covariance_[i]);
        const double cov_v2_c = information(layout.trait2_[i], layout.covariance_[i]);
        if (v1 * v2 > 0) {
            rg[i] = std::sqrt(v1 * v2);
            if (rg[i] > 0) rg[i] = covariance_value / rg[i];
            rg_variance[i] = rg[i] * rg[i] * (var_v1 / (4 * v1 * v1) + var_v2 / (4 * v2 * v2) + var_c / (covariance_value * covariance_value) + cov_v1_v2 / (2 * v1 * v2) - cov_v1_c / (v1 * covariance_value) - cov_v2_c / (v2 * covariance_value));
        }

        if (layout.trait1_.size() == 2) rg_names.emplace_back("rG");
        else {
            std::stringstream strstrm;
            strstrm << "rG" << i + 1;
            rg_names.push_back(strstrm.str());
        }
    }
}

template <typename Scalar>
void bivariate_reml::fill_genetic_components(const Matrix<Scalar>& grm,
                                             const std::vector<int>& row_map,
                                             const std::vector<int>& column_map,
                                             const std::vector<int>& nms1,
                                             const std::vector<int>& nms2,
                                             int n1, int n2,
                                             Components<Scalar>& components, int pos) {
    for (int j = 0; j < n1; j++) {
        for (int i = 0; i < n1; i++) {
            components[pos].insertBackUncompressed(i, j) =
                grm(row_map[nms1[i]], column_map[nms1[j]]);
        }
    }
    components[pos].finalize();
    pos++;

    for (int j = 0; j < n2; j++) {
        for (int i = 0; i < n2; i++) {
            components[pos].insertBackUncompressed(i + n1, j + n1) =
                grm(row_map[nms2[i]], column_map[nms2[j]]);
        }
    }
    components[pos].finalize();
    pos++;

    for (int j = 0; j < n1; j++) {
        for (int i = 0; i < n2; i++) {
            components[pos].insertBackUncompressed(i + n1, j) =
                grm(row_map[nms2[i]], column_map[nms1[j]]);
        }
    }
    for (int j = 0; j < n2; j++) {
        for (int i = 0; i < n1; i++) {
            components[pos].insertBackUncompressed(i, j + n1) =
                grm(row_map[nms1[i]], column_map[nms2[j]]);
        }
    }
    components[pos].finalize();
}

template <typename Scalar>
void bivariate_reml::fill_residual_components(const std::vector<int>& nms1,
                                              const std::vector<int>& nms2,
                                              int n1, int n2, bool ignore_ce,
                                              Components<Scalar>& components, int pos) {
    for (int i = 0; i < n1; i++) {
        components[pos].insertBackUncompressed(i, i) = static_cast<Scalar>(1.0);
    }
    components[pos].finalize();
    pos++;

    for (int i = 0; i < n2; i++) {
        components[pos].insertBackUncompressed(i + n1, i + n1) =
            static_cast<Scalar>(1.0);
    }
    components[pos].finalize();
    pos++;

    if (ignore_ce) return;

    for (int j = 0; j < n1; j++) {
        for (int i = 0; i < n2; i++) {
            if (nms2[i] == nms1[j]) {
                components[pos].insertBackUncompressed(i + n1, j) =
                    static_cast<Scalar>(1.0);
            }
        }
    }
    for (int j = 0; j < n2; j++) {
        for (int i = 0; i < n1; i++) {
            if (nms1[i] == nms2[j]) {
                components[pos].insertBackUncompressed(i, j + n1) =
                    static_cast<Scalar>(1.0);
            }
        }
    }
}

template <typename Scalar>
bivariate_reml::Matrix<Scalar> bivariate_reml::stack_design(
    const Matrix<Scalar>& design, const std::vector<int>& nms1,
    const std::vector<int>& nms2, int n1, int n2) {
    const auto columns = static_cast<int>(design.cols());
    Matrix<Scalar> stacked = Matrix<Scalar>::Zero(n1 + n2, 2 * columns);
    for (int i = 0; i < n1; i++) {
        stacked.row(i).head(columns) = design.row(nms1[i]);
    }
    for (int i = 0; i < n2; i++) {
        stacked.row(n1 + i).tail(columns) = design.row(nms2[i]);
    }
    return stacked;
}

template <typename Scalar>
void bivariate_reml::update_fixed_correlation_components(
    const Vector<Scalar>& previous_variance,
    const CorrelationLayout& reduced_layout,
    const CorrelationLayout& original_layout,
    const std::vector<double>& fixed_correlation_values,
    const Components<Scalar>& original_components,
    Components<Scalar>& updated_components) {
    for (std::size_t i = 0; i < fixed_correlation_values.size(); i++) {
        const double g1 = previous_variance[reduced_layout.trait1_[i]];
        const double g2 = previous_variance[reduced_layout.trait2_[i]];
        const int trait1 = original_layout.trait1_[i];
        const int trait2 = original_layout.trait2_[i];
        const int covariance = original_layout.covariance_[i];
        updated_components[trait1] = original_components[trait1] +
                                     original_components[covariance] *
                                         (0.5 * fixed_correlation_values[i] * std::sqrt(g2 / g1));
        updated_components[trait2] = original_components[trait2] +
                                     original_components[covariance] *
                                         (0.5 * fixed_correlation_values[i] * std::sqrt(g1 / g2));
    }
}

template <typename Scalar>
bool bivariate_reml::invert_v(const Components<Scalar>& sparse_components,
                              const std::vector<int>& component_indices, int sample_count,
                              const Vector<Scalar>& previous_variance,
                              Matrix<Scalar>& inverse, double& logdet, int& method,
                              const gcta_linalg::ExecutionContext& execution_context) {
    logdet = 0.0;
    inverse = Matrix<Scalar>::Zero(sample_count, sample_count);

    for (std::size_t i = 0; i < component_indices.size(); i++) {
        double cur_varcmp = previous_variance[i];
        #pragma omp parallel for
        for (int k = 0; k < sparse_components[component_indices[i]].outerSize(); ++k) {
            for (typename Sparse<Scalar>::InnerIterator it(sparse_components[component_indices[i]], k); it; ++it) {
                inverse(it.row(), it.col()) += it.value() * cur_varcmp;
            }
        }
    }

    if (method == 0) {
        if (execution_context.backend == gcta_linalg::BackendKind::Cuda) {
            bool ok = false;
            if constexpr (std::is_same<Scalar, double>::value) {
                ok = gcta_linalg::cholesky_inverse(execution_context, inverse, logdet);
            } else {
                Eigen::MatrixXd promoted = inverse.template cast<double>();
                ok = gcta_linalg::cholesky_inverse(execution_context, promoted, logdet);
                if (ok) inverse = promoted.template cast<Scalar>();
            }
            if (!ok) method = 1;
        } else if (!comput_inverse_logdet_ldlt(inverse, logdet)) {
            method = 1;
        }
    }
    if (method == 1) {
        // Cholesky failed above or the method selected LU, which only the CPU implements.
        reml_inversion::note_lu_fallback(execution_context);
        if (!comput_inverse_logdet_lu(inverse, logdet)) LOGGER.e(0, "the variance-covariance matrix V is not invertible.");
    }
    return true;
}

template bool bivariate_reml::invert_v<float>(const Components<float>&,
                                              const std::vector<int>&, int, const Vector<float>&, Matrix<float>&, double&, int&,
                                              const gcta_linalg::ExecutionContext&);
template bool bivariate_reml::invert_v<double>(const Components<double>&,
                                               const std::vector<int>&, int, const Vector<double>&, Matrix<double>&, double&, int&,
                                               const gcta_linalg::ExecutionContext&);

template void bivariate_reml::fill_genetic_components<float>(
    const Matrix<float>&, const std::vector<int>&, const std::vector<int>&,
    const std::vector<int>&, const std::vector<int>&, int, int,
    Components<float>&, int);
template void bivariate_reml::fill_genetic_components<double>(
    const Matrix<double>&, const std::vector<int>&, const std::vector<int>&,
    const std::vector<int>&, const std::vector<int>&, int, int,
    Components<double>&, int);

template void bivariate_reml::fill_residual_components<float>(
    const std::vector<int>&, const std::vector<int>&, int, int, bool,
    Components<float>&, int);
template void bivariate_reml::fill_residual_components<double>(
    const std::vector<int>&, const std::vector<int>&, int, int, bool,
    Components<double>&, int);

template void bivariate_reml::reserve_components<float>(Components<float>&,
                                                        const ComponentPlan&);
template void bivariate_reml::reserve_components<double>(Components<double>&,
                                                         const ComponentPlan&);

template bivariate_reml::Matrix<float> bivariate_reml::stack_design<float>(
    const Matrix<float>&, const std::vector<int>&, const std::vector<int>&,
    int, int);
template bivariate_reml::Matrix<double> bivariate_reml::stack_design<double>(
    const Matrix<double>&, const std::vector<int>&, const std::vector<int>&,
    int, int);

template void bivariate_reml::update_fixed_correlation_components<float>(
    const Vector<float>&, const CorrelationLayout&, const CorrelationLayout&,
    const std::vector<double>&, const Components<float>&,
    Components<float>&);
template void bivariate_reml::update_fixed_correlation_components<double>(
    const Vector<double>&, const CorrelationLayout&, const CorrelationLayout&,
    const std::vector<double>&, const Components<double>&,
    Components<double>&);

template void bivariate_reml::constrain_correlation<float>(Vector<float>&,
                                                           const CorrelationLayout&, bool, double, bool&);
template void bivariate_reml::constrain_correlation<double>(Vector<double>&,
                                                            const CorrelationLayout&, bool, double, bool&);

template void bivariate_reml::calculate_correlation<float>(const Vector<float>&,
                                                           const Matrix<float>&, const CorrelationLayout&, Vector<float>&,
                                                           Vector<float>&, std::vector<std::string>&);
template void bivariate_reml::calculate_correlation<double>(const Vector<double>&,
                                                            const Matrix<double>&, const CorrelationLayout&, Vector<double>&,
                                                            Vector<double>&, std::vector<std::string>&);
