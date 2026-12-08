#include "analysis/reml/BivariateREML.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
using Matrix = bivariate_reml::Matrix<Scalar>;

template <typename Scalar>
using Vector = bivariate_reml::Vector<Scalar>;

template <typename Scalar>
using Sparse = bivariate_reml::Sparse<Scalar>;

template <typename Scalar>
using Components = bivariate_reml::Components<Scalar>;

using Dense = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>;

template <typename Scalar>
Sparse<Scalar> make_sparse(std::initializer_list<std::initializer_list<double>> rows) {
    Sparse<Scalar> result(static_cast<int>(rows.size()),
                          rows.size() == 0 ? 0 : static_cast<int>(rows.begin()->size()));
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double value : values) {
            if (value != 0.0) result.coeffRef(row, column) = static_cast<Scalar>(value);
            column++;
        }
        row++;
    }
    result.makeCompressed();
    return result;
}

template <typename Scalar>
Dense dense_component(const Sparse<Scalar>& component) {
    Dense dense = Dense::Zero(component.rows(), component.cols());
    for (int k = 0; k < component.outerSize(); k++) {
        for (typename Sparse<Scalar>::InnerIterator it(component, k); it; ++it) {
            dense(it.row(), it.col()) = static_cast<double>(it.value());
        }
    }
    return dense;
}

// Independent dense V from the selected sparse components, without Eigen's
// sparse matrix product and without the module under test.
template <typename Scalar>
Dense form_v(const Components<Scalar>& components,
             const std::vector<int>& component_indices,
             const Vector<Scalar>& variance) {
    const int sample_count = components.empty() ? 0 : components[0].rows();
    Dense total = Dense::Zero(sample_count, sample_count);
    for (std::size_t i = 0; i < component_indices.size(); i++) {
        total += dense_component(components[component_indices[i]]) *
                 static_cast<double>(variance[i]);
    }
    return total;
}

Dense minor_of(const Dense& source, int row, int column) {
    Dense minor(source.rows() - 1, source.cols() - 1);
    int minor_row = 0;
    for (int i = 0; i < source.rows(); i++) {
        if (i == row) continue;
        int minor_column = 0;
        for (int j = 0; j < source.cols(); j++) {
            if (j == column) continue;
            minor(minor_row, minor_column++) = source(i, j);
        }
        minor_row++;
    }
    return minor;
}

// Laplace cofactor expansion: independent of Eigen's factorisations and of
// LAPACK.
double determinant(const Dense& source) {
    if (source.rows() == 1) return source(0, 0);
    if (source.rows() == 2) {
        return source(0, 0) * source(1, 1) - source(0, 1) * source(1, 0);
    }
    double result = 0.0;
    for (int j = 0; j < source.cols(); j++) {
        const double sign = (j % 2 == 0) ? 1.0 : -1.0;
        result += sign * source(0, j) * determinant(minor_of(source, 0, j));
    }
    return result;
}

Dense inverse_by_cofactors(const Dense& source) {
    const double det = determinant(source);
    Dense result(source.rows(), source.cols());
    for (int i = 0; i < source.rows(); i++) {
        for (int j = 0; j < source.cols(); j++) {
            const double sign = ((i + j) % 2 == 0) ? 1.0 : -1.0;
            result(j, i) = sign * determinant(minor_of(source, i, j)) / det;
        }
    }
    return result;
}

template <typename Scalar>
bool check_matrix(const Matrix<Scalar>& actual, const Dense& expected,
                  double tolerance, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            const auto actual_value = static_cast<double>(actual(i, j));
            const double expected_value = expected(i, j);
            const double scale = std::max(1.0, std::abs(expected_value));
            if (std::abs(actual_value - expected_value) > tolerance * scale) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actual_value << " != " << expected_value << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool check_dense(const Dense& actual, const Dense& expected,
                 double tolerance, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "dense matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            const double scale = std::max(1.0, std::abs(expected(i, j)));
            if (std::abs(actual(i, j) - expected(i, j)) > tolerance * scale) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actual(i, j) << " != " << expected(i, j) << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool check_close(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

// Fixture for the fixed-correlation component update: 18 symmetric sparse
// components with off-diagonal entries. The original layout rebuilds
// components 0,4,7 and 1,5,8 from covariances 2,6,9; the reduced layout reads
// trait variances at 10..15; 3,16,17 are decoys. No index is shared between the
// two layouts, so using one for the other lands on a different component.
template <typename Scalar>
Components<Scalar> fixed_correlation_components() {
    Components<Scalar> components;
    for (int k = 0; k < 18; k++) {
        const double diagonal = 1.0 + 0.25 * k;
        const double side = 0.125 * (k + 1);
        components.push_back(make_sparse<Scalar>({{diagonal, side, 0.0},
                                                  {side, diagonal + 0.5, 0.25},
                                                  {0.0, 0.25, diagonal + 1.0}}));
    }
    return components;
}

template <typename Scalar>
Vector<Scalar> fixed_correlation_variance(double offset, double step) {
    Vector<Scalar> variance(18);
    for (int i = 0; i < 18; i++) {
        variance[i] = static_cast<Scalar>(offset + step * i);
    }
    return variance;
}

// Independent dense oracle. A rebuilt component is its original component plus
// the original covariance times half the fixed correlation and the variance
// ratio; every other slot keeps the value already present.
template <typename Scalar>
std::vector<Dense> fixed_correlation_oracle(
    const Vector<Scalar>& previous_variance,
    const bivariate_reml::CorrelationLayout& reduced_layout,
    const bivariate_reml::CorrelationLayout& original_layout,
    const std::vector<double>& fixed_correlation_values,
    const Components<Scalar>& original_components) {
    std::vector<Dense> expected;
    for (const Sparse<Scalar>& component : original_components) {
        expected.push_back(dense_component(component));
    }
    for (std::size_t i = 0; i < fixed_correlation_values.size(); i++) {
        const int trait1 = original_layout.trait1_[i];
        const int trait2 = original_layout.trait2_[i];
        const int covariance = original_layout.covariance_[i];
        const double g1 =
            static_cast<double>(previous_variance[reduced_layout.trait1_[i]]);
        const double g2 =
            static_cast<double>(previous_variance[reduced_layout.trait2_[i]]);
        const double trait1_factor =
            0.5 * fixed_correlation_values[i] * std::sqrt(g2 / g1);
        const double trait2_factor =
            0.5 * fixed_correlation_values[i] * std::sqrt(g1 / g2);
        expected[trait1] = dense_component(original_components[trait1]) +
                           dense_component(original_components[covariance]) * trait1_factor;
        expected[trait2] = dense_component(original_components[trait2]) +
                           dense_component(original_components[covariance]) * trait2_factor;
    }
    return expected;
}

template <typename Scalar>
bool check_fixed_correlation_components(const Components<Scalar>& actual,
                                        const std::vector<Dense>& expected,
                                        const std::vector<int>& written,
                                        double tolerance, const std::string& label) {
    if (!check(actual.size() == expected.size(), "component counts differ")) {
        return false;
    }
    for (std::size_t k = 0; k < actual.size(); k++) {
        const Dense dense = dense_component(actual[k]);
        if (dense.rows() != expected[k].rows() ||
            dense.cols() != expected[k].cols()) {
            std::cerr << label << " component " << k << " has the wrong size"
                      << std::endl;
            return false;
        }
        if (std::find(written.begin(), written.end(), k) != written.end()) {
            if (!check_dense(dense, expected[k], tolerance, label.c_str())) {
                return false;
            }
            continue;
        }
        for (int i = 0; i < dense.rows(); i++) {
            for (int j = 0; j < dense.cols(); j++) {
                if (dense(i, j) != expected[k](i, j)) {
                    std::cerr << label << " changed untouched component " << k
                              << " at " << i << "," << j << ": " << dense(i, j)
                              << " != " << expected[k](i, j) << std::endl;
                    return false;
                }
            }
        }
    }
    return true;
}

template <typename Scalar>
bool test_update_fixed_correlation(double tolerance) {
    const Components<Scalar> components = fixed_correlation_components<Scalar>();
    const Vector<Scalar> variance = fixed_correlation_variance<Scalar>(0.5, 0.25);
    const bivariate_reml::CorrelationLayout original_layout{
        {0, 4, 7}, {1, 5, 8}, {2, 6, 9}};
    const bivariate_reml::CorrelationLayout reduced_layout{
        {10, 11, 12}, {13, 14, 15}, {}};
    const std::vector<double> fixed_values{0.75, -0.5, 0.25};

    Components<Scalar> updated = components;
    updated[16] = make_sparse<Scalar>({{9.5, -1.25, 0.0},
                                       {-1.25, 8.5, 0.75},
                                       {0.0, 0.75, 7.5}});

    std::vector<Dense> expected = fixed_correlation_oracle(
        variance, reduced_layout, original_layout, fixed_values, components);
    expected[16] = dense_component(updated[16]);

    bivariate_reml::update_fixed_correlation_components(
        variance, reduced_layout, original_layout, fixed_values, components, updated);

    const std::vector<int> written{0, 1, 4, 5, 7, 8};
    return check_fixed_correlation_components(
        updated, expected, written, tolerance,
        "fixed-correlation component update differs");
}

// The second call starts from the components already rebuilt by the first call
// with a different variance vector. Rebuilding from the original components
// must reproduce the oracle; accumulating on the earlier result must not.
template <typename Scalar>
bool test_update_fixed_correlation_rebuild(double tolerance) {
    const Components<Scalar> components = fixed_correlation_components<Scalar>();
    const bivariate_reml::CorrelationLayout original_layout{
        {0, 4, 7}, {1, 5, 8}, {2, 6, 9}};
    const bivariate_reml::CorrelationLayout reduced_layout{
        {10, 11, 12}, {13, 14, 15}, {}};
    const std::vector<double> fixed_values{0.75, -0.5, 0.25};
    const Vector<Scalar> first_variance = fixed_correlation_variance<Scalar>(0.5, 0.25);
    const Vector<Scalar> second_variance = fixed_correlation_variance<Scalar>(5.0, -0.2);

    const std::vector<Dense> first_expected = fixed_correlation_oracle(
        first_variance, reduced_layout, original_layout, fixed_values, components);
    const std::vector<Dense> second_expected = fixed_correlation_oracle(
        second_variance, reduced_layout, original_layout, fixed_values, components);

    // The two variance vectors must move the rebuilt components differently,
    // otherwise this fixture cannot see an accumulation.
    bool distinguishes = false;
    for (std::size_t k = 0; k < components.size() && !distinguishes; k++) {
        for (int i = 0; i < first_expected[k].rows() && !distinguishes; i++) {
            for (int j = 0; j < first_expected[k].cols(); j++) {
                if (first_expected[k](i, j) != second_expected[k](i, j)) {
                    distinguishes = true;
                    break;
                }
            }
        }
    }
    if (!check(distinguishes,
               "rebuild fixture does not distinguish the variance vectors")) {
        return false;
    }

    Components<Scalar> updated = components;
    const std::vector<int> written{0, 1, 4, 5, 7, 8};
    bivariate_reml::update_fixed_correlation_components(
        first_variance, reduced_layout, original_layout, fixed_values, components,
        updated);
    if (!check_fixed_correlation_components(updated, first_expected, written, tolerance,
                                            "first fixed-correlation update differs")) {
        return false;
    }

    bivariate_reml::update_fixed_correlation_components(
        second_variance, reduced_layout, original_layout, fixed_values, components,
        updated);
    return check_fixed_correlation_components(
        updated, second_expected, written, tolerance,
        "second fixed-correlation update accumulated the first");
}

// SPD, non-contiguous component indices with unselected decoy components.
template <typename Scalar>
bool test_spd_non_contiguous(double tolerance) {
    const int sample_count = 4;
    const Components<Scalar> components{
        make_sparse<Scalar>({{4.0, 1.0, 0.0, 0.0},
                             {1.0, 2.0, 0.0, 0.0},
                             {0.0, 0.0, 3.0, 0.5},
                             {0.0, 0.0, 0.5, 1.0}}),
        make_sparse<Scalar>({{10.0, 0.0, 0.0, 0.0},
                             {0.0, 20.0, 0.0, 0.0},
                             {0.0, 0.0, 30.0, 0.0},
                             {0.0, 0.0, 0.0, 40.0}}),
        make_sparse<Scalar>({{1.0, 0.25, 0.0, 0.0},
                             {0.25, 1.0, 0.0, 0.0},
                             {0.0, 0.0, 2.0, 0.5},
                             {0.0, 0.0, 0.5, 1.0}}),
        make_sparse<Scalar>({{7.0, 0.0, 0.0, 0.0},
                             {0.0, 7.0, 0.0, 0.0},
                             {0.0, 0.0, 7.0, 0.0},
                             {0.0, 0.0, 0.0, 7.0}})};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.5), static_cast<Scalar>(0.75);
    const std::vector<int> component_indices{0, 2};

    Matrix<Scalar> inverse = Matrix<Scalar>::Constant(sample_count, sample_count,
                                                      static_cast<Scalar>(99.0));
    double logdet = 42.0;
    int method = 0;
    if (!check(bivariate_reml::invert_v(components, component_indices, sample_count,
                                        variance, inverse, logdet, method),
               "non-contiguous SPD inversion failed")) return false;
    if (!check(method == 0, "SPD inversion did not stay on the Cholesky method")) return false;

    const Dense total = form_v(components, component_indices, variance);
    const Dense expected = inverse_by_cofactors(total);
    const double expected_logdet = std::log(std::abs(determinant(total)));

    // The two 2x2 diagonal blocks give a literal cross-check of the oracle.
    const double first_det = 4.33984375;
    const double second_det = 3.359375;
    Dense block_expected = Dense::Zero(sample_count, sample_count);
    block_expected(0, 0) = 1.75 / first_det;
    block_expected(0, 1) = block_expected(1, 0) = -0.6875 / first_det;
    block_expected(1, 1) = 2.75 / first_det;
    block_expected(2, 2) = 1.25 / second_det;
    block_expected(2, 3) = block_expected(3, 2) = -0.625 / second_det;
    block_expected(3, 3) = 3.0 / second_det;

    return check_matrix(inverse, expected, tolerance,
                        "non-contiguous SPD inverse differs") &&
           check_matrix(block_expected, expected, tolerance,
                        "closed-form block inverse differs from the cofactor oracle") &&
           check_close(logdet, expected_logdet, tolerance,
                       "non-contiguous SPD logdet differs") &&
           check_close(logdet, std::log(first_det * second_det), tolerance,
                       "non-contiguous SPD logdet differs from the block logdet");
}

// V = [[1,2,0],[2,1,0],[0,0,3]] is indefinite but nonsingular: Cholesky fails
// at the second pivot while LU succeeds.
template <typename Scalar>
bool test_cholesky_fallback(double tolerance) {
    const int sample_count = 3;
    const Components<Scalar> components{
        make_sparse<Scalar>({{1.0, 2.0, 0.0},
                             {2.0, 1.0, 0.0},
                             {0.0, 0.0, 3.0}})};
    Vector<Scalar> variance(1);
    variance << static_cast<Scalar>(1.0);
    const std::vector<int> component_indices{0};

    Matrix<Scalar> inverse = Matrix<Scalar>::Constant(sample_count, sample_count,
                                                      static_cast<Scalar>(-5.0));
    double logdet = -17.0;
    int method = 0;
    if (!check(bivariate_reml::invert_v(components, component_indices, sample_count,
                                        variance, inverse, logdet, method),
               "indefinite inversion failed")) return false;
    if (!check(method == 1, "Cholesky failure did not switch to the LU method")) return false;

    Dense expected = Dense::Zero(sample_count, sample_count);
    expected(0, 0) = -1.0 / 3.0;
    expected(0, 1) = expected(1, 0) = 2.0 / 3.0;
    expected(1, 1) = -1.0 / 3.0;
    expected(2, 2) = 1.0 / 3.0;

    return check_matrix(inverse, expected, tolerance,
                        "indefinite LU inverse differs") &&
           check_close(logdet, std::log(9.0), tolerance,
                       "indefinite LU log|det| differs");
}

// Starting on method 1 must use LU on the new matrix and replace every piece of
// state left by an earlier Cholesky call.
template <typename Scalar>
bool test_lu_entry_point(double tolerance) {
    const int sample_count = 4;
    const Components<Scalar> cholesky_components{
        make_sparse<Scalar>({{3.0, 0.5, 0.0, 0.0},
                             {0.5, 2.0, 0.0, 0.0},
                             {0.0, 0.0, 4.0, 1.0},
                             {0.0, 0.0, 1.0, 3.0}})};
    Vector<Scalar> cholesky_variance(1);
    cholesky_variance << static_cast<Scalar>(1.0);

    Matrix<Scalar> cholesky_inverse;
    double cholesky_logdet = 0.0;
    int cholesky_method = 0;
    if (!check(bivariate_reml::invert_v(cholesky_components, {0}, sample_count,
                                        cholesky_variance, cholesky_inverse,
                                        cholesky_logdet, cholesky_method),
               "preliminary Cholesky inversion failed")) return false;
    if (!check(cholesky_method == 0, "preliminary inversion did not stay on Cholesky")) return false;

    const Components<Scalar> components{
        make_sparse<Scalar>({{4.0, 1.0, 0.0, 0.0},
                             {1.0, 4.0, 0.0, 0.0},
                             {0.0, 0.0, 2.0, 1.0},
                             {0.0, 0.0, 1.0, 2.0}})};
    Vector<Scalar> variance(1);
    variance << static_cast<Scalar>(1.0);

    Matrix<Scalar> inverse = cholesky_inverse;
    double logdet = cholesky_logdet;
    int method = 1;
    if (!check(bivariate_reml::invert_v(components, {0}, sample_count, variance,
                                        inverse, logdet, method),
               "LU entry-point inversion failed")) return false;
    if (!check(method == 1, "LU entry point was restored to the Cholesky method")) return false;

    Dense expected = Dense::Zero(sample_count, sample_count);
    expected(0, 0) = 4.0 / 15.0;
    expected(0, 1) = expected(1, 0) = -1.0 / 15.0;
    expected(1, 1) = 4.0 / 15.0;
    expected(2, 2) = 2.0 / 3.0;
    expected(2, 3) = expected(3, 2) = -1.0 / 3.0;
    expected(3, 3) = 2.0 / 3.0;

    return check_matrix(inverse, expected, tolerance,
                        "LU entry-point inverse differs") &&
           check_close(logdet, std::log(45.0), tolerance,
                       "LU entry-point log|det| differs");
}

// Selected order {1,0} with variances {0.75,0.5}; both components carry
// off-diagonal entries, including entries shared by both components.
template <typename Scalar>
bool test_sparse_ordering_and_symmetry(double tolerance) {
    const int sample_count = 4;
    const Components<Scalar> components{
        make_sparse<Scalar>({{2.0, 0.25, 0.0, 0.75},
                             {0.25, 1.5, 0.0, 0.0},
                             {0.0, 0.0, 2.0, 0.25},
                             {0.75, 0.0, 0.25, 2.0}}),
        make_sparse<Scalar>({{2.0, 0.0, 0.0, 0.5},
                             {0.0, 3.0, 0.5, 0.0},
                             {0.0, 0.5, 2.5, 0.0},
                             {0.5, 0.0, 0.0, 1.5}})};
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.75), static_cast<Scalar>(0.5);
    const std::vector<int> component_indices{1, 0};

    Matrix<Scalar> inverse;
    double logdet = 0.0;
    int method = 0;
    if (!check(bivariate_reml::invert_v(components, component_indices, sample_count,
                                        variance, inverse, logdet, method),
               "ordered sparse inversion failed")) return false;
    if (!check(method == 0, "ordered sparse inversion left the Cholesky method")) return false;

    const Dense total = form_v(components, component_indices, variance);
    const Dense expected = inverse_by_cofactors(total);
    const double expected_logdet = std::log(std::abs(determinant(total)));

    // formV walks componentIndices in order; recompute with the component
    // vector order reversed into {component1, component0} and confirm the same
    // dense V, so the selected order and variances are paired correctly.
    const Components<Scalar> reversed_components{components[1], components[0]};
    Vector<Scalar> reversed_variance(2);
    reversed_variance << static_cast<Scalar>(0.75), static_cast<Scalar>(0.5);
    const Dense reversed = form_v(reversed_components, {0, 1}, reversed_variance);
    if (!check_dense(reversed, total, tolerance,
                     "reversed component order changed the dense V")) return false;

    for (int i = 0; i < sample_count; i++) {
        for (int j = 0; j < sample_count; j++) {
            if (inverse(i, j) != inverse(j, i)) {
                std::cerr << "symmetric writeback differs at " << i << "," << j << std::endl;
                return false;
            }
        }
    }

    return check_matrix(inverse, expected, tolerance,
                        "ordered sparse inverse differs") &&
           check_close(logdet, expected_logdet, tolerance,
                       "ordered sparse logdet differs");
}

// A deliberately asymmetric 6x6 matrix with one zero entry.
template <typename Scalar>
Matrix<Scalar> bivariate_grm_fixture() {
    Matrix<Scalar> grm(6, 6);
    for (int row_index = 0; row_index < 6; row_index++) {
        for (int col_index = 0; col_index < 6; col_index++) {
            grm(row_index, col_index) = static_cast<Scalar>(100.0 * row_index + col_index + 0.25);
        }
    }
    grm(4, 1) = static_cast<Scalar>(0.0);
    return grm;
}

template <typename Scalar>
Components<Scalar> empty_components(int count, int size) {
    Components<Scalar> components;
    const std::vector<int> capacity(size, size);
    for (int i = 0; i < count; i++) {
        components.push_back(Sparse<Scalar>(size, size));
    }
    // Moves during vector growth drop the uncompressed reservation, so reserve
    // only after every component exists.
    for (int i = 0; i < count; i++) {
        components[i].reserve(capacity);
    }
    return components;
}

template <typename Scalar>
int stored_entry_count(const Sparse<Scalar>& component) {
    int count = 0;
    for (int k = 0; k < component.outerSize(); k++) {
        for (typename Sparse<Scalar>::InnerIterator it(component, k); it; ++it) {
            count++;
        }
    }
    return count;
}

struct GeneticBlocks {
    Dense trait1_;
    Dense trait2_;
    Dense covariance_;
};

GeneticBlocks keep_map_genetic_blocks() {
    GeneticBlocks blocks;
    blocks.trait1_ = (Dense(5, 5) << 101.25, 102.25, 105.25, 0.0, 0.0,
                      201.25, 202.25, 205.25, 0.0, 0.0,
                      501.25, 502.25, 505.25, 0.0, 0.0,
                      0.0, 0.0, 0.0, 0.0, 0.0,
                      0.0, 0.0, 0.0, 0.0, 0.0)
                         .finished();
    blocks.trait2_ = (Dense(5, 5) << 0.0, 0.0, 0.0, 0.0, 0.0,
                      0.0, 0.0, 0.0, 0.0, 0.0,
                      0.0, 0.0, 0.0, 0.0, 0.0,
                      0.0, 0.0, 0.0, 404.25, 405.25,
                      0.0, 0.0, 0.0, 504.25, 505.25)
                         .finished();
    blocks.covariance_ = (Dense(5, 5) << 0.0, 0.0, 0.0, 104.25, 105.25,
                          0.0, 0.0, 0.0, 204.25, 205.25,
                          0.0, 0.0, 0.0, 504.25, 505.25,
                          0.0, 402.25, 405.25, 0.0, 0.0,
                          501.25, 502.25, 505.25, 0.0, 0.0)
                             .finished();
    return blocks;
}

struct ResidualBlocks {
    Dense trait1_;
    Dense trait2_;
    Dense covariance_;
};

ResidualBlocks residual_blocks() {
    ResidualBlocks blocks;
    blocks.trait1_ = (Dense(5, 5) << 1.0, 0.0, 0.0, 0.0, 0.0,
                      0.0, 1.0, 0.0, 0.0, 0.0,
                      0.0, 0.0, 1.0, 0.0, 0.0,
                      0.0, 0.0, 0.0, 0.0, 0.0,
                      0.0, 0.0, 0.0, 0.0, 0.0)
                         .finished();
    blocks.trait2_ = (Dense(5, 5) << 0.0, 0.0, 0.0, 0.0, 0.0,
                      0.0, 0.0, 0.0, 0.0, 0.0,
                      0.0, 0.0, 0.0, 0.0, 0.0,
                      0.0, 0.0, 0.0, 1.0, 0.0,
                      0.0, 0.0, 0.0, 0.0, 1.0)
                         .finished();
    blocks.covariance_ = (Dense(5, 5) << 0.0, 0.0, 0.0, 0.0, 0.0,
                          0.0, 0.0, 0.0, 0.0, 0.0,
                          0.0, 0.0, 0.0, 0.0, 1.0,
                          0.0, 0.0, 0.0, 0.0, 0.0,
                          0.0, 0.0, 1.0, 0.0, 0.0)
                             .finished();
    return blocks;
}

// Literal component plans for G = 1, 2 with and without the residual
// covariance, all at the asymmetric sizes n1 = 3 and n2 = 2.
struct PlanOracle {
    int genetic_component_count_;
    bool ignore_ce_;
    int component_count_;
    std::vector<int> component_indices_;
    bivariate_reml::CorrelationLayout correlation_;
    std::vector<bivariate_reml::ReserveCapacity> reserve_;
};

std::vector<PlanOracle> component_plan_oracles() {
    return {
        {1, false, 6, {0, 1, 2, 3, 4, 5}, {{0, 3}, {1, 4}, {2, 5}}, {{3, 0}, {0, 2}, {2, 3}, {1, 0}, {0, 1}, {2, 3}}},
        {1, true, 5, {0, 1, 2, 3, 4}, {{0, 3}, {1, 4}, {2}}, {{3, 0}, {0, 2}, {2, 3}, {1, 0}, {0, 1}}},
        {2, false, 9, {0, 1, 2, 3, 4, 5, 6, 7, 8}, {{0, 3, 6}, {1, 4, 7}, {2, 5, 8}}, {{3, 0}, {0, 2}, {2, 3}, {3, 0}, {0, 2}, {2, 3}, {1, 0}, {0, 1}, {2, 3}}},
        {2, true, 8, {0, 1, 2, 3, 4, 5, 6, 7}, {{0, 3, 6}, {1, 4, 7}, {2, 5}}, {{3, 0}, {0, 2}, {2, 3}, {3, 0}, {0, 2}, {2, 3}, {1, 0}, {0, 1}}},
    };
}

bool check_component_plan(const bivariate_reml::ComponentPlan& plan,
                          const PlanOracle& oracle) {
    const std::string label =
        "plan G=" + std::to_string(oracle.genetic_component_count_) +
        (oracle.ignore_ce_ ? " ignoreCe" : " keepCe");
    if (!check(plan.n1_ == 3 && plan.n2_ == 2,
               (label + " sample sizes differ").c_str())) return false;
    if (!check(static_cast<int>(plan.component_indices_.size()) ==
                   oracle.component_count_,
               (label + " component count differs").c_str())) return false;
    for (int i = 0; i < oracle.component_count_; i++) {
        if (!check(plan.component_indices_[i] == i,
                   (label + " component index " + std::to_string(i) +
                    " differs")
                       .c_str())) return false;
    }
    if (!check(plan.component_indices_ == oracle.component_indices_,
               (label + " component indices differ").c_str())) return false;
    if (!check(plan.correlation_.trait1_ == oracle.correlation_.trait1_,
               (label + " trait 1 positions differ").c_str())) return false;
    if (!check(plan.correlation_.trait2_ == oracle.correlation_.trait2_,
               (label + " trait 2 positions differ").c_str())) return false;
    if (!check(plan.correlation_.covariance_ == oracle.correlation_.covariance_,
               (label + " covariance positions differ").c_str())) return false;
    if (!check(static_cast<int>(plan.reserve_.size()) == oracle.component_count_,
               (label + " reserve pair count differs").c_str())) return false;
    for (int i = 0; i < oracle.component_count_; i++) {
        if (!check(plan.reserve_[i] == oracle.reserve_[i],
                   (label + " reserve pair " + std::to_string(i) +
                    " differs")
                       .c_str())) return false;
    }
    return true;
}

bool test_component_plans() {
    for (const PlanOracle& oracle : component_plan_oracles()) {
        const bivariate_reml::ComponentPlan plan =
            bivariate_reml::make_component_plan(
                oracle.genetic_component_count_, 3, 2, oracle.ignore_ce_);
        if (!check_component_plan(plan, oracle)) return false;
    }
    return true;
}

template <typename Scalar>
bool test_component_plan_application(double tolerance) {
    const Matrix<Scalar> grm = bivariate_grm_fixture<Scalar>();
    const std::vector<int> keep{1, 4, 2, 5};
    const std::vector<int> nms1{0, 2, 3};
    const std::vector<int> nms2{1, 3};
    const int n1 = 3;
    const int n2 = 2;
    const GeneticBlocks genetic = keep_map_genetic_blocks();
    const ResidualBlocks residual = residual_blocks();

    for (const PlanOracle& oracle : component_plan_oracles()) {
        const bivariate_reml::ComponentPlan plan =
            bivariate_reml::make_component_plan(
                oracle.genetic_component_count_, n1, n2, oracle.ignore_ce_);
        const std::string label =
            "plan application G=" + std::to_string(oracle.genetic_component_count_) +
            (oracle.ignore_ce_ ? " ignoreCe" : " keepCe");

        Components<Scalar> components;
        bivariate_reml::reserve_components(components, plan);
        if (!check(static_cast<int>(components.size()) == oracle.component_count_,
                   (label + " component count differs").c_str())) return false;
        for (int i = 0; i < oracle.component_count_; i++) {
            if (!check(components[i].rows() == n1 + n2 &&
                           components[i].cols() == n1 + n2,
                       (label + " component size differs").c_str())) return false;
        }

        for (int k = 0; k < oracle.genetic_component_count_; k++) {
            const int pos = plan.correlation_.trait1_[k];
            bivariate_reml::fill_genetic_components(
                grm, keep, keep, nms1, nms2, n1, n2, components, pos);
            if (!check_dense(dense_component(components[pos]), genetic.trait1_,
                             tolerance, (label + " genetic trait 1 differs").c_str()) ||
                !check_dense(dense_component(components[pos + 1]), genetic.trait2_,
                             tolerance, (label + " genetic trait 2 differs").c_str()) ||
                !check_dense(dense_component(components[pos + 2]),
                             genetic.covariance_, tolerance,
                             (label + " genetic covariance differs").c_str())) {
                return false;
            }
            if (!check(stored_entry_count(components[pos]) == 9,
                       (label + " genetic trait 1 entry count differs").c_str()) ||
                !check(stored_entry_count(components[pos + 1]) == 4,
                       (label + " genetic trait 2 entry count differs").c_str()) ||
                !check(stored_entry_count(components[pos + 2]) == 12,
                       (label + " genetic covariance entry count differs").c_str())) {
                return false;
            }
        }

        const int residual_pos = plan.correlation_.trait1_.back();
        bivariate_reml::fill_residual_components(
            nms1, nms2, n1, n2, oracle.ignore_ce_, components, residual_pos);
        if (!check_dense(dense_component(components[residual_pos]), residual.trait1_,
                         tolerance, (label + " residual trait 1 differs").c_str()) ||
            !check_dense(dense_component(components[residual_pos + 1]), residual.trait2_,
                         tolerance, (label + " residual trait 2 differs").c_str())) {
            return false;
        }
        if (!check(stored_entry_count(components[residual_pos]) == 3,
                   (label + " residual trait 1 entry count differs").c_str()) ||
            !check(stored_entry_count(components[residual_pos + 1]) == 2,
                   (label + " residual trait 2 entry count differs").c_str())) {
            return false;
        }
        if (!oracle.ignore_ce_) {
            if (!check_dense(dense_component(components[residual_pos + 2]),
                             residual.covariance_, tolerance,
                             (label + " residual covariance differs").c_str())) {
                return false;
            }
            if (!check(stored_entry_count(components[residual_pos + 2]) == 2,
                       (label + " residual covariance entry count differs").c_str())) {
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool test_genetic_components_keep_map(double tolerance) {
    const Matrix<Scalar> grm = bivariate_grm_fixture<Scalar>();
    const std::vector<int> keep{1, 4, 2, 5};
    const std::vector<int> nms1{0, 2, 3};
    const std::vector<int> nms2{1, 3};
    const int n1 = 3;
    const int n2 = 2;
    Components<Scalar> components = empty_components<Scalar>(9, n1 + n2);

    bivariate_reml::fill_genetic_components(
        grm, keep, keep, nms1, nms2, n1, n2, components, 0);

    const GeneticBlocks expected = keep_map_genetic_blocks();

    if (!check_dense(dense_component(components[0]), expected.trait1_, tolerance,
                     "keep-map G1 differs")) return false;
    if (!check_dense(dense_component(components[1]), expected.trait2_, tolerance,
                     "keep-map G2 differs")) return false;
    if (!check_dense(dense_component(components[2]), expected.covariance_, tolerance,
                     "keep-map GC differs")) return false;

    return check(stored_entry_count(components[0]) == 9,
                 "keep-map G1 stored entry count differs") &&
           check(stored_entry_count(components[1]) == 4,
                 "keep-map G2 stored entry count differs") &&
           check(stored_entry_count(components[2]) == 12,
                 "keep-map GC stored entry count differs");
}

template <typename Scalar>
bool test_genetic_components_mixed_maps(double tolerance) {
    const Matrix<Scalar> grm = bivariate_grm_fixture<Scalar>();
    const std::vector<int> keep{1, 4, 2, 5};
    const std::vector<int> kp{4, 0, 3, 1};
    const std::vector<int> nms1{0, 2, 3};
    const std::vector<int> nms2{1, 3};
    const int n1 = 3;
    const int n2 = 2;
    Components<Scalar> components = empty_components<Scalar>(9, n1 + n2);

    bivariate_reml::fill_genetic_components(
        grm, kp, keep, nms1, nms2, n1, n2, components, 0);

    const Dense expected_g1 = (Dense(5, 5) << 0.0, 402.25, 405.25, 0.0, 0.0,
                               301.25, 302.25, 305.25, 0.0, 0.0,
                               101.25, 102.25, 105.25, 0.0, 0.0,
                               0.0, 0.0, 0.0, 0.0, 0.0,
                               0.0, 0.0, 0.0, 0.0, 0.0)
                                  .finished();
    const Dense expected_g2 = (Dense(5, 5) << 0.0, 0.0, 0.0, 0.0, 0.0,
                               0.0, 0.0, 0.0, 0.0, 0.0,
                               0.0, 0.0, 0.0, 0.0, 0.0,
                               0.0, 0.0, 0.0, 4.25, 5.25,
                               0.0, 0.0, 0.0, 104.25, 105.25)
                                  .finished();
    const Dense expected_gc = (Dense(5, 5) << 0.0, 0.0, 0.0, 404.25, 405.25,
                               0.0, 0.0, 0.0, 304.25, 305.25,
                               0.0, 0.0, 0.0, 104.25, 105.25,
                               1.25, 2.25, 5.25, 0.0, 0.0,
                               101.25, 102.25, 105.25, 0.0, 0.0)
                                  .finished();

    // The same fixture selected with kp x kp or keep x keep gives different
    // G1 values, so the mixed map must be used.
    const Dense keep_g1 = (Dense(3, 3) << 101.25, 102.25, 105.25,
                           201.25, 202.25, 205.25,
                           501.25, 502.25, 505.25)
                              .finished();
    const Dense kp_g1 = (Dense(3, 3) << 404.25, 403.25, 0.0,
                         304.25, 303.25, 301.25,
                         104.25, 103.25, 101.25)
                            .finished();
    if (!check(expected_g1(0, 0) != keep_g1(0, 0) &&
                   expected_g1(0, 0) != kp_g1(0, 0),
               "mixed-map fixture does not distinguish the map layouts")) {
        return false;
    }

    if (!check_dense(dense_component(components[0]), expected_g1, tolerance,
                     "mixed-map G1 differs")) return false;
    if (!check_dense(dense_component(components[1]), expected_g2, tolerance,
                     "mixed-map G2 differs")) return false;
    if (!check_dense(dense_component(components[2]), expected_gc, tolerance,
                     "mixed-map GC differs")) return false;

    const Dense actual_gc = dense_component(components[2]);
    if (!check_close(actual_gc(0, 4), 405.25, tolerance,
                     "mixed-map GC upper sentinel differs") ||
        !check_close(actual_gc(4, 0), 101.25, tolerance,
                     "mixed-map GC lower sentinel differs")) {
        return false;
    }
    if (!check(stored_entry_count(components[0]) == 9,
               "mixed-map G1 stored entry count differs") ||
        !check(stored_entry_count(components[1]) == 4,
               "mixed-map G2 stored entry count differs") ||
        !check(stored_entry_count(components[2]) == 12,
               "mixed-map GC stored entry count differs")) {
        return false;
    }

    // A second GRM at pos 3 must land in blocks 3, 4 and 5 and nowhere else.
    bivariate_reml::fill_genetic_components(
        grm, kp, keep, nms1, nms2, n1, n2, components, 3);
    if (!check_dense(dense_component(components[3]), expected_g1, tolerance,
                     "second-GRM G1 placement differs") ||
        !check_dense(dense_component(components[4]), expected_g2, tolerance,
                     "second-GRM G2 placement differs") ||
        !check_dense(dense_component(components[5]), expected_gc, tolerance,
                     "second-GRM GC placement differs")) {
        return false;
    }
    for (int pos = 6; pos < 9; pos++) {
        if (!check_dense(dense_component(components[pos]), Dense::Zero(n1 + n2, n1 + n2),
                         tolerance, "genetic fill wrote a residual component")) {
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool test_residual_components(double tolerance) {
    const std::vector<int> nms1{0, 2, 3};
    const std::vector<int> nms2{1, 3};
    const int n1 = 3;
    const int n2 = 2;
    Components<Scalar> components = empty_components<Scalar>(9, n1 + n2);

    bivariate_reml::fill_residual_components(
        nms1, nms2, n1, n2, false, components, 6);

    const ResidualBlocks expected = residual_blocks();

    if (!check_dense(dense_component(components[6]), expected.trait1_, tolerance,
                     "residual E1 differs") ||
        !check_dense(dense_component(components[7]), expected.trait2_, tolerance,
                     "residual E2 differs") ||
        !check_dense(dense_component(components[8]), expected.covariance_, tolerance,
                     "residual EC differs")) {
        return false;
    }
    const Dense actual_ec = dense_component(components[8]);
    if (!check_close(actual_ec(4, 2), 1.0, tolerance,
                     "residual EC lower overlap differs") ||
        !check_close(actual_ec(2, 4), 1.0, tolerance,
                     "residual EC upper overlap differs")) {
        return false;
    }
    if (!check(stored_entry_count(components[6]) == 3,
               "residual E1 stored entry count differs") ||
        !check(stored_entry_count(components[7]) == 2,
               "residual E2 stored entry count differs") ||
        !check(stored_entry_count(components[8]) == 2,
               "residual EC stored entry count differs")) {
        return false;
    }

    // ignoreCe must leave a pre-existing component at pos+2 untouched.
    Components<Scalar> ignored = empty_components<Scalar>(9, n1 + n2);
    ignored[8].insertBackUncompressed(0, 1) = static_cast<Scalar>(7.5);
    ignored[8].finalize();
    bivariate_reml::fill_residual_components(
        nms1, nms2, n1, n2, true, ignored, 6);
    if (!check_dense(dense_component(ignored[6]), expected.trait1_, tolerance,
                     "ignored-residual E1 differs") ||
        !check_dense(dense_component(ignored[7]), expected.trait2_, tolerance,
                     "ignored-residual E2 differs")) {
        return false;
    }
    const Dense sentinel = dense_component(ignored[8]);
    Dense expected_sentinel = Dense::Zero(n1 + n2, n1 + n2);
    expected_sentinel(0, 1) = 7.5;
    return check_dense(sentinel, expected_sentinel, tolerance,
                       "ignoreCe touched the residual covariance component") &&
           check(stored_entry_count(ignored[8]) == 1,
                 "ignoreCe created entries in the residual covariance component");
}

// The 4x3 design is asymmetric and every stacked row copies one design row
// into one half of the output, so a transposed, interleaved or zero-filled
// layout lands on a different value.
template <typename Scalar>
bool test_stack_design() {
    Matrix<Scalar> design(4, 3);
    design << 1, 2, 3,
        4, 5, 6,
        7, 8, 9,
        10, 11, 12;
    const std::vector<int> nms1{0, 2, 3};
    const std::vector<int> nms2{1, 3};
    const int n1 = 3;
    const int n2 = 2;

    const Dense expected = (Dense(5, 6) << 1.0, 2.0, 3.0, 0.0, 0.0, 0.0,
                            7.0, 8.0, 9.0, 0.0, 0.0, 0.0,
                            10.0, 11.0, 12.0, 0.0, 0.0, 0.0,
                            0.0, 0.0, 0.0, 4.0, 5.0, 6.0,
                            0.0, 0.0, 0.0, 10.0, 11.0, 12.0)
                               .finished();
    const Dense expected_design = (Dense(4, 3) << 1.0, 2.0, 3.0,
                                   4.0, 5.0, 6.0,
                                   7.0, 8.0, 9.0,
                                   10.0, 11.0, 12.0)
                                      .finished();

    const Matrix<Scalar> stacked =
        bivariate_reml::stack_design(design, nms1, nms2, n1, n2);

    return check_matrix(stacked, expected, 0.0, "stacked design differs") &&
           check_matrix(design, expected_design, 0.0,
                        "stacked design mutated its input");
}

template <typename Scalar>
bool test_genetic_component_layouts(double tolerance) {
    return test_genetic_components_keep_map<Scalar>(tolerance) &&
           test_genetic_components_mixed_maps<Scalar>(tolerance);
}

struct Symmetric2Eigen {
    double small_;
    double large_;
    Dense small_vector_;
    Dense large_vector_;
};

// Explicit 2x2 self-adjoint eigendecomposition, without Eigen's solver.
Symmetric2Eigen decompose2(double variance1, double variance2, double covariance) {
    const double midpoint = 0.5 * (variance1 + variance2);
    const double radius = std::sqrt(0.25 * (variance1 - variance2) * (variance1 - variance2) + covariance * covariance);
    Symmetric2Eigen result;
    result.small_ = midpoint - radius;
    result.large_ = midpoint + radius;

    Dense small_vector(2, 1);
    if (covariance != 0.0) {
        small_vector(0, 0) = covariance;
        small_vector(1, 0) = result.small_ - variance1;
    } else if (variance1 <= variance2) {
        small_vector(0, 0) = 1.0;
        small_vector(1, 0) = 0.0;
    } else {
        small_vector(0, 0) = 0.0;
        small_vector(1, 0) = 1.0;
    }
    small_vector /= std::sqrt(small_vector(0, 0) * small_vector(0, 0) +
                              small_vector(1, 0) * small_vector(1, 0));
    result.small_vector_ = small_vector;

    Dense large_vector(2, 1);
    large_vector(0, 0) = -small_vector(1, 0);
    large_vector(1, 0) = small_vector(0, 0);
    result.large_vector_ = large_vector;
    return result;
}

Dense reconstruct2(double small, double large, const Symmetric2Eigen& eigen) {
    return small * eigen.small_vector_ * eigen.small_vector_.transpose() +
           large * eigen.large_vector_ * eigen.large_vector_.transpose();
}

// Literal legacy bending formula for the two ordered eigenvalues.
void bend2(double& small, double& large, double diagonal_scale) {
    const double original_mean = 0.5 * (small + large);
    double sum = 0.0;
    double last_negative = 0.0;
    const double values[2] = {small, large};
    for (double value : values) {
        if (value < 0.0) {
            sum += value;
            last_negative = -value;
        }
    }
    const double weight = sum * sum / diagonal_scale + 1.0;
    if (small < 0.0) small = last_negative * (sum - small) * (sum - small) / weight;
    if (large < 0.0) large = last_negative * (sum - large) * (sum - large) / weight;
    const double new_mean = 0.5 * (small + large);
    small *= original_mean / new_mean;
    large *= original_mean / new_mean;
}

Dense constrained_expected(const Dense& matrix, double diagonal_scale) {
    const Symmetric2Eigen eigen = decompose2(matrix(0, 0), matrix(1, 1), matrix(0, 1));
    if (std::min(eigen.small_, eigen.large_) > 0.0) return matrix;
    double small = eigen.small_;
    double large = eigen.large_;
    bend2(small, large, diagonal_scale);
    return reconstruct2(small, large, eigen);
}

std::vector<double> constrain_oracle(std::vector<double> values,
                                     const bivariate_reml::CorrelationLayout& layout,
                                     bool ignore_residual_covariance,
                                     double diagonal_scale, bool backward) {
    const auto covariance_count = static_cast<int>(layout.covariance_.size());
    int variance_offset = static_cast<int>(layout.trait1_.size()) - covariance_count;
    if (ignore_residual_covariance) variance_offset--;
    for (int step = 0; step < covariance_count; step++) {
        const int c_pos = backward ? covariance_count - 1 - step : step;
        const int v_pos = c_pos + variance_offset;
        Dense matrix(2, 2);
        matrix(0, 0) = values[layout.trait1_[v_pos]];
        matrix(1, 1) = values[layout.trait2_[v_pos]];
        matrix(0, 1) = matrix(1, 0) = values[layout.covariance_[c_pos]];
        const Dense expected = constrained_expected(matrix, diagonal_scale);
        values[layout.trait1_[v_pos]] = expected(0, 0);
        values[layout.trait2_[v_pos]] = expected(1, 1);
        values[layout.covariance_[c_pos]] = expected(0, 1);
    }
    return values;
}

// Explicit J^T H J for correlation = covarianceValue / sqrt(V1 V2), with
// J_V1 = -correlation / (2 V1), J_V2 = -correlation / (2 V2), J_covarianceValue = 1 / sqrt(V1 V2).
double correlation_variance_oracle(const Dense& varcmp, const Dense& information,
                                   const bivariate_reml::CorrelationLayout& layout,
                                   int component) {
    const int i1 = layout.trait1_[component];
    const int i2 = layout.trait2_[component];
    const int ic = layout.covariance_[component];
    const double v1 = varcmp(i1, 0);
    const double v2 = varcmp(i2, 0);
    const double covariance_value = varcmp(ic, 0);
    const double correlation = covariance_value / std::sqrt(v1 * v2);
    const double j_v1 = -correlation / (2 * v1);
    const double j_v2 = -correlation / (2 * v2);
    const double j_c = 1.0 / std::sqrt(v1 * v2);
    return j_v1 * j_v1 * information(i1, i1) +
           j_v2 * j_v2 * information(i2, i2) +
           j_c * j_c * information(ic, ic) +
           2.0 * (j_v1 * j_v2 * information(i1, i2) +
                  j_v1 * j_c * information(i1, ic) +
                  j_v2 * j_c * information(i2, ic));
}

Dense correlation_information(int size) {
    Dense block(3, 3);
    block << 0.010225, 0.001345, -0.000712,
        0.001345, 0.013520, 0.001153,
        -0.000712, 0.001153, 0.015840;
    Dense information = Dense::Zero(size, size);
    for (int block_index = 0; block_index < size / 3; block_index++) {
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                information(3 * block_index + i, 3 * block_index + j) =
                    (block_index == 0 ? 1.0 : 1.6) * block(i, j);
            }
        }
    }
    return information;
}

template <typename Scalar>
bool test_constrain_single(double tolerance) {
    const bivariate_reml::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    const double diagonal_scale = 0.01;
    const std::vector<double> input{1.1, 0.7, 1.05, 0.5, 0.6, 0.1};
    const std::vector<double> expected =
        constrain_oracle(input, layout, false, diagonal_scale, true);
    Vector<Scalar> varcmp(static_cast<int>(input.size()));
    for (std::size_t i = 0; i < input.size(); i++) {
        varcmp[i] = static_cast<Scalar>(input[i]);
    }

    bool note_emitted = false;
    bivariate_reml::constrain_correlation(varcmp, layout, false, diagonal_scale,
                                          note_emitted);

    if (!check(std::abs(expected[0] - input[0]) > 1e-6,
               "single non-PD constrain fixture did not bend")) return false;
    if (!check_close(static_cast<double>(varcmp[3]), input[3], tolerance,
                     "positive-definite residual trait 1 variance was modified")) {
        return false;
    }
    if (!check_close(static_cast<double>(varcmp[4]), input[4], tolerance,
                     "positive-definite residual trait 2 variance was modified")) {
        return false;
    }
    for (std::size_t i = 0; i < input.size(); i++) {
        if (!check_close(static_cast<double>(varcmp[i]), expected[i], tolerance,
                         "single constrained component differs")) return false;
    }
    return true;
}

template <typename Scalar>
bool test_constrain_positive_definite(double tolerance) {
    const bivariate_reml::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    Vector<Scalar> varcmp(6);
    varcmp << static_cast<Scalar>(0.9), static_cast<Scalar>(1.4),
        static_cast<Scalar>(0.35), static_cast<Scalar>(0.7),
        static_cast<Scalar>(0.8), static_cast<Scalar>(0.2);

    bool note_emitted = false;
    bivariate_reml::constrain_correlation(varcmp, layout, false, 0.01, note_emitted);

    return check(varcmp[0] == static_cast<Scalar>(0.9),
                 "positive-definite trait 1 variance was modified") &&
           check(varcmp[1] == static_cast<Scalar>(1.4),
                 "positive-definite trait 2 variance was modified") &&
           check(varcmp[2] == static_cast<Scalar>(0.35),
                 "positive-definite covariance was modified") &&
           check_close(static_cast<double>(varcmp[0]), 0.9, tolerance,
                       "positive-definite trait 1 variance changed") &&
           check_close(static_cast<double>(varcmp[1]), 1.4, tolerance,
                       "positive-definite trait 2 variance changed") &&
           check_close(static_cast<double>(varcmp[2]), 0.35, tolerance,
                       "positive-definite covariance changed") &&
           check_close(static_cast<double>(varcmp[3]), 0.7, tolerance,
                       "positive-definite residual trait 1 variance changed") &&
           check_close(static_cast<double>(varcmp[4]), 0.8, tolerance,
                       "positive-definite residual trait 2 variance changed") &&
           check_close(static_cast<double>(varcmp[5]), 0.2, tolerance,
                       "positive-definite residual covariance changed");
}

// Ignoring the residual covariance removes the final covariance position, so
// the last genetic block pairs with trait positions 3 and 4.
template <typename Scalar>
bool test_constrain_ignore_residual(double tolerance) {
    const bivariate_reml::CorrelationLayout layout{
        {0, 3, 6}, {1, 4, 7}, {2, 5}};
    const double diagonal_scale = 0.01;
    const std::vector<double> input{
        0.9, 0.8, 0.95, 1.3, 0.6, 0.75, 0.5, 0.4};
    const std::vector<double> expected =
        constrain_oracle(input, layout, true, diagonal_scale, true);
    Vector<Scalar> varcmp(static_cast<int>(input.size()));
    for (std::size_t i = 0; i < input.size(); i++) {
        varcmp[i] = static_cast<Scalar>(input[i]);
    }

    bool note_emitted = false;
    bivariate_reml::constrain_correlation(varcmp, layout, true, diagonal_scale,
                                          note_emitted);

    if (!check(std::abs(expected[0] - input[0]) > 1e-6,
               "ignored-residual fixture did not bend the first component")) {
        return false;
    }
    if (!check_close(static_cast<double>(varcmp[3]), input[3], tolerance,
                     "ignored-residual fixture changed the second trait 1 variance")) {
        return false;
    }
    if (!check_close(static_cast<double>(varcmp[4]), input[4], tolerance,
                     "ignored-residual fixture changed the second trait 2 variance")) {
        return false;
    }
    if (!check_close(static_cast<double>(varcmp[5]), input[5], tolerance,
                     "ignored-residual fixture changed the second covariance")) {
        return false;
    }
    for (std::size_t i = 0; i < input.size(); i++) {
        if (!check_close(static_cast<double>(varcmp[i]), expected[i], tolerance,
                         "ignored-residual constrained component differs")) {
            return false;
        }
    }
    return true;
}

// Repeated positions make the iteration order visible: the backward oracle
// writes position 0 before the earlier covariance block reads it.
template <typename Scalar>
bool test_constrain_backward_order(double tolerance) {
    const bivariate_reml::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 0}};
    const double diagonal_scale = 0.01;
    const std::vector<double> input{0.6, 0.8, 1.0, 0.3, 0.5};
    const std::vector<double> expected =
        constrain_oracle(input, layout, false, diagonal_scale, true);
    const std::vector<double> forward =
        constrain_oracle(input, layout, false, diagonal_scale, false);
    bool order_matters = false;
    for (std::size_t i = 0; i < input.size(); i++) {
        if (std::abs(expected[i] - forward[i]) > 1e-9) order_matters = true;
    }
    if (!check(order_matters, "backward-order fixture does not distinguish order")) {
        return false;
    }

    Vector<Scalar> varcmp(static_cast<int>(input.size()));
    for (std::size_t i = 0; i < input.size(); i++) {
        varcmp[i] = static_cast<Scalar>(input[i]);
    }
    bool note_emitted = false;
    bivariate_reml::constrain_correlation(varcmp, layout, false, diagonal_scale,
                                          note_emitted);

    for (std::size_t i = 0; i < input.size(); i++) {
        if (!check_close(static_cast<double>(varcmp[i]), expected[i], tolerance,
                         "backward-order constrained component differs")) {
            return false;
        }
    }
    return true;
}

template <typename Scalar>
Dense scalar_to_dense(const Vector<Scalar>& source) {
    Dense result(source.size(), 1);
    const int num_values = static_cast<int>(source.size());
    for (int i = 0; i < num_values; i++) {
        result(i, 0) = static_cast<double>(source[i]);
    }
    return result;
}

template <typename Scalar>
Dense scalar_to_dense(const Matrix<Scalar>& source) {
    Dense result(source.rows(), source.cols());
    for (int i = 0; i < source.rows(); i++) {
        for (int j = 0; j < source.cols(); j++) {
            result(i, j) = static_cast<double>(source(i, j));
        }
    }
    return result;
}

template <typename Scalar>
Matrix<Scalar> dense_to_scalar(const Dense& source) {
    Matrix<Scalar> result(source.rows(), source.cols());
    for (int i = 0; i < source.rows(); i++) {
        for (int j = 0; j < source.cols(); j++) {
            result(i, j) = static_cast<Scalar>(source(i, j));
        }
    }
    return result;
}

template <typename Scalar>
bool test_calculate_single(double tolerance) {
    const bivariate_reml::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    Vector<Scalar> varcmp(6);
    varcmp << static_cast<Scalar>(0.8), static_cast<Scalar>(1.1),
        static_cast<Scalar>(0.55), static_cast<Scalar>(0.6),
        static_cast<Scalar>(0.7), static_cast<Scalar>(0.1);
    const Dense information_dense = correlation_information(6);

    Vector<Scalar> rg;
    Vector<Scalar> rg_variance;
    std::vector<std::string> names;
    bivariate_reml::calculate_correlation(varcmp, dense_to_scalar<Scalar>(information_dense),
                                          layout, rg, rg_variance, names);

    const Dense varcmp_dense = scalar_to_dense(varcmp);
    const double expected_rg = varcmp_dense(2, 0) /
                               std::sqrt(varcmp_dense(0, 0) * varcmp_dense(1, 0));
    const double expected_variance =
        correlation_variance_oracle(varcmp_dense, information_dense, layout, 0);

    return check(rg.size() == 1, "single correlation vector has the wrong size") &&
           check(rg_variance.size() == 1,
                 "single correlation variance vector has the wrong size") &&
           check(names.size() == 1 && names[0] == "rG",
                 "single correlation name differs") &&
           check_close(static_cast<double>(rg[0]), expected_rg, tolerance,
                       "single genetic correlation differs") &&
           check_close(static_cast<double>(rg_variance[0]), expected_variance, tolerance,
                       "single genetic correlation variance differs");
}

template <typename Scalar>
bool test_calculate_multiple(double tolerance) {
    const bivariate_reml::CorrelationLayout layout{
        {0, 3, 6}, {1, 4, 7}, {2, 5, 8}};
    Vector<Scalar> varcmp(9);
    varcmp << static_cast<Scalar>(0.8), static_cast<Scalar>(1.1),
        static_cast<Scalar>(0.55), static_cast<Scalar>(1.35),
        static_cast<Scalar>(0.85), static_cast<Scalar>(-0.42),
        static_cast<Scalar>(0.5), static_cast<Scalar>(0.6),
        static_cast<Scalar>(0.1);
    const Dense information_dense = correlation_information(9);

    Vector<Scalar> rg;
    Vector<Scalar> rg_variance;
    std::vector<std::string> names{"existing"};
    bivariate_reml::calculate_correlation(varcmp, dense_to_scalar<Scalar>(information_dense),
                                          layout, rg, rg_variance, names);

    const Dense varcmp_dense = scalar_to_dense(varcmp);
    if (!check(rg.size() == 2 && rg_variance.size() == 2,
               "multiple correlation vectors have the wrong size")) return false;
    if (!check(names.size() == 3 && names[0] == "existing" &&
                   names[1] == "rG1" && names[2] == "rG2",
               "multiple correlation names were not appended")) return false;
    for (int i = 0; i < 2; i++) {
        const double expected_rg =
            varcmp_dense(layout.covariance_[i], 0) /
            std::sqrt(varcmp_dense(layout.trait1_[i], 0) *
                      varcmp_dense(layout.trait2_[i], 0));
        const double expected_variance =
            correlation_variance_oracle(varcmp_dense, information_dense, layout, i);
        if (!check_close(static_cast<double>(rg[i]), expected_rg, tolerance,
                         "multiple genetic correlation differs")) return false;
        if (!check_close(static_cast<double>(rg_variance[i]), expected_variance,
                         tolerance,
                         "multiple genetic correlation variance differs")) return false;
    }
    return true;
}

template <typename Scalar>
bool test_calculate_non_positive_product(double tolerance) {
    const bivariate_reml::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    const Dense information_dense = correlation_information(6);
    const double values[2][3] = {{0.0, 1.2, 0.4}, {-0.8, 1.2, 0.4}};

    for (const auto& row : values) {
        Vector<Scalar> varcmp(6);
        varcmp << static_cast<Scalar>(row[0]),
            static_cast<Scalar>(row[1]), static_cast<Scalar>(row[2]),
            static_cast<Scalar>(0.5), static_cast<Scalar>(0.6),
            static_cast<Scalar>(0.1);
        Vector<Scalar> rg;
        Vector<Scalar> rg_variance;
        std::vector<std::string> names;
        bivariate_reml::calculate_correlation(
            varcmp, dense_to_scalar<Scalar>(information_dense), layout, rg,
            rg_variance, names);
        if (!check(rg.size() == 1 && rg_variance.size() == 1,
                   "non-positive product vectors have the wrong size")) return false;
        if (!check(static_cast<double>(rg[0]) == 0.0,
                   "non-positive product did not leave rg at zero")) return false;
        if (!check(static_cast<double>(rg_variance[0]) == 0.0,
                   "non-positive product did not leave the variance at zero")) {
            return false;
        }
        if (!check_close(static_cast<double>(rg_variance[0]), 0.0, tolerance,
                         "non-positive product variance differs from zero")) {
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool test_calculate_zero_covariance(double tolerance) {
    const bivariate_reml::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    Vector<Scalar> varcmp(6);
    varcmp << static_cast<Scalar>(0.9), static_cast<Scalar>(1.1),
        static_cast<Scalar>(0.0), static_cast<Scalar>(0.5),
        static_cast<Scalar>(0.6), static_cast<Scalar>(0.1);
    const Dense information_dense = correlation_information(6);

    Vector<Scalar> rg;
    Vector<Scalar> rg_variance;
    std::vector<std::string> names;
    bivariate_reml::calculate_correlation(varcmp, dense_to_scalar<Scalar>(information_dense),
                                          layout, rg, rg_variance, names);

    return check(rg.size() == 1 && rg_variance.size() == 1,
                 "zero covariance vectors have the wrong size") &&
           check(static_cast<double>(rg[0]) == 0.0,
                 "zero covariance did not leave rg at zero") &&
           check(std::isnan(static_cast<double>(rg_variance[0])),
                 "zero covariance did not propagate a NaN variance") &&
           check_close(static_cast<double>(rg[0]), 0.0, tolerance,
                       "zero covariance correlation differs from zero");
}

// Inputs chosen so that rounding sqrt(V1 V2) and covarianceValue / sqrt(V1 V2) to float
// changes both the correlation and its variance beyond 1e-8 relative.
bool test_float_scalar_rounding() {
    const bivariate_reml::CorrelationLayout layout{{0, 3}, {1, 4}, {2, 5}};
    const float v1 = 0.05f;
    const float v2 = 0.25f;
    const float covariance_value = -0.1f;

    Vector<float> varcmp(6);
    varcmp << v1, v2, covariance_value, 0.5f, 0.6f, 0.1f;
    Dense information_dense = Dense::Zero(6, 6);
    information_dense(0, 0) = 20.0;
    information_dense(0, 1) = information_dense(1, 0) = 3.0;
    information_dense(0, 2) = information_dense(2, 0) = -2.0;
    information_dense(1, 1) = 24.0;
    information_dense(1, 2) = information_dense(2, 1) = 4.0;
    information_dense(2, 2) = 18.0;
    information_dense(3, 3) = 0.7;
    information_dense(4, 4) = 0.8;
    information_dense(5, 5) = 0.2;
    Matrix<float> information = dense_to_scalar<float>(information_dense);

    Vector<float> rg;
    Vector<float> rg_variance;
    std::vector<std::string> names;
    bivariate_reml::calculate_correlation(varcmp, information, layout, rg, rg_variance,
                                          names);

    const Dense varcmp_dense = scalar_to_dense(varcmp);
    const Dense information_from_scalar = scalar_to_dense(information);
    const double root = std::sqrt(varcmp_dense(0, 0) * varcmp_dense(1, 0));
    const float expected_rg =
        static_cast<float>(static_cast<double>(covariance_value) /
                           static_cast<double>(static_cast<float>(root)));
    const double bracket =
        correlation_variance_oracle(varcmp_dense, information_from_scalar, layout, 0) /
        ((varcmp_dense(2, 0) / root) * (varcmp_dense(2, 0) / root));
    const auto expected_variance = static_cast<float>(
        static_cast<double>(expected_rg * expected_rg) * bracket);
    const auto promoted_rg = static_cast<float>(varcmp_dense(2, 0) / root);
    const auto promoted_variance = static_cast<float>(
        (varcmp_dense(2, 0) / root) * (varcmp_dense(2, 0) / root) * bracket);

    if (!check(std::abs(static_cast<double>(promoted_rg - expected_rg)) >
                   1e-8 * std::max(1.0, std::abs(static_cast<double>(expected_rg))),
               "rounding fixture does not distinguish the correlation rounding")) {
        return false;
    }
    if (!check(std::abs(static_cast<double>(promoted_variance - expected_variance)) >
                   1e-8 * std::max(1.0, std::abs(static_cast<double>(expected_variance))),
               "rounding fixture does not distinguish the variance rounding")) {
        return false;
    }
    return check_close(static_cast<double>(rg[0]), static_cast<double>(expected_rg),
                       1e-8, "float correlation lost the Scalar rounding") &&
           check_close(static_cast<double>(rg_variance[0]),
                       static_cast<double>(expected_variance), 1e-8,
                       "float correlation variance lost the Scalar rounding");
}

template <typename Scalar>
bool run_constrain_tests(double tolerance) {
    return test_constrain_single<Scalar>(tolerance) &&
           test_constrain_positive_definite<Scalar>(tolerance) &&
           test_constrain_ignore_residual<Scalar>(tolerance) &&
           test_constrain_backward_order<Scalar>(tolerance);
}

template <typename Scalar>
bool run_calculate_tests(double tolerance) {
    return test_calculate_single<Scalar>(tolerance) &&
           test_calculate_multiple<Scalar>(tolerance) &&
           test_calculate_non_positive_product<Scalar>(tolerance) &&
           test_calculate_zero_covariance<Scalar>(tolerance);
}

template <typename Scalar>
bool run_all(double tolerance) {
    return test_spd_non_contiguous<Scalar>(tolerance) &&
           test_cholesky_fallback<Scalar>(tolerance) &&
           test_lu_entry_point<Scalar>(tolerance) &&
           test_sparse_ordering_and_symmetry<Scalar>(tolerance) &&
           test_genetic_component_layouts<Scalar>(tolerance) &&
           test_residual_components<Scalar>(tolerance) &&
           test_component_plan_application<Scalar>(tolerance) &&
           test_stack_design<Scalar>() &&
           run_constrain_tests<Scalar>(tolerance) &&
           run_calculate_tests<Scalar>(tolerance) &&
           test_update_fixed_correlation<Scalar>(tolerance) &&
           test_update_fixed_correlation_rebuild<Scalar>(tolerance);
}

} // namespace

int main() {
    bool passed = true;
    if (!test_component_plans()) {
        std::cerr << "bivariate component plan checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<float>(2e-4)) {
        std::cerr << "float bivariate REML inversion checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<double>(1e-10)) {
        std::cerr << "double bivariate REML inversion checks failed" << std::endl;
        passed = false;
    }
    if (!test_float_scalar_rounding()) {
        std::cerr << "float bivariate REML correlation rounding checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
