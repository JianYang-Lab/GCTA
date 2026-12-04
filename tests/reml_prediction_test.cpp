#include "analysis/reml/REMLPrediction.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <iostream>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool check_close(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

template <typename Scalar>
using Matrix = reml_prediction::Matrix<Scalar>;

template <typename Scalar>
using Vector = reml_prediction::Vector<Scalar>;

template <typename Scalar>
using Sparse = reml_prediction::Sparse<Scalar>;

template <typename Scalar>
using Components = reml_prediction::Components<Scalar>;

using Grid = std::vector<std::vector<double>>;

template <typename Scalar>
Matrix<Scalar> make_matrix(std::initializer_list<std::initializer_list<double>> rows) {
    const auto row_count = static_cast<int>(rows.size());
    const int column_count = row_count == 0 ? 0 : static_cast<int>(rows.begin()->size());
    Matrix<Scalar> result(row_count, column_count);
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double entry : values) result(row, column++) = static_cast<Scalar>(entry);
        row++;
    }
    return result;
}

// A symmetric component whose diagonal and off-diagonal entries are distinct
// for every scale, so using the wrong component index is visible.
template <typename Scalar>
Matrix<Scalar> make_component(int size, double scale, double off_scale) {
    Matrix<Scalar> result(size, size);
    for (int row = 0; row < size; row++) {
        for (int column = 0; column < size; column++) {
            double entry = 0.0;
            if (row == column) entry = scale * (1.0 + 0.1 * row);
            else if ((row + column) % 3 == 0) {
                entry = off_scale / (1.0 + row + column);
            }
            result(row, column) = static_cast<Scalar>(entry);
        }
    }
    return result;
}

template <typename Scalar>
Sparse<Scalar> make_sparse(const Matrix<Scalar>& matrix) {
    Sparse<Scalar> result(matrix.rows(), matrix.cols());
    for (int row = 0; row < matrix.rows(); row++) {
        for (int column = 0; column < matrix.cols(); column++) {
            if (matrix(row, column) != static_cast<Scalar>(0.0)) {
                result.coeffRef(row, column) = matrix(row, column);
            }
        }
    }
    result.makeCompressed();
    return result;
}

template <typename Scalar>
std::vector<double> to_values(const Vector<Scalar>& vector) {
    std::vector<double> values(static_cast<size_t>(vector.size()));
    const int num_values = static_cast<int>(vector.size());
    for (int i = 0; i < num_values; i++) {
        values[static_cast<size_t>(i)] = static_cast<double>(vector[i]);
    }
    return values;
}

template <typename Scalar>
Grid to_grid(const Matrix<Scalar>& matrix) {
    Grid grid(static_cast<size_t>(matrix.rows()),
              std::vector<double>(static_cast<size_t>(matrix.cols()), 0.0));
    for (int row = 0; row < matrix.rows(); row++) {
        for (int column = 0; column < matrix.cols(); column++) {
            grid[static_cast<size_t>(row)][static_cast<size_t>(column)] =
                static_cast<double>(matrix(row, column));
        }
    }
    return grid;
}

template <typename Scalar>
std::vector<Grid> to_grid(const std::vector<Matrix<Scalar>>& components) {
    std::vector<Grid> grids;
    for (const Matrix<Scalar>& component : components) grids.push_back(to_grid(component));
    return grids;
}

template <typename Scalar>
std::vector<Grid> to_grid(const Components<Scalar>& components) {
    std::vector<Grid> grids;
    for (const Sparse<Scalar>& component : components) {
        Grid grid(static_cast<size_t>(component.rows()),
                  std::vector<double>(static_cast<size_t>(component.cols()), 0.0));
        for (int k = 0; k < component.outerSize(); k++) {
            for (typename Sparse<Scalar>::InnerIterator it(component, k); it; ++it) {
                grid[static_cast<size_t>(it.row())][static_cast<size_t>(it.col())] =
                    static_cast<double>(it.value());
            }
        }
        grids.push_back(grid);
    }
    return grids;
}

// (A * py) * variance for every selected component, accumulated by direct
// scalar loops rather than by a matrix product.
Grid direct_random_effects(const std::vector<Grid>& components,
                           const std::vector<int>& component_indices,
                           const std::vector<double>& py,
                           const std::vector<double>& variance) {
    const size_t sample_count = py.size();
    Grid result(sample_count, std::vector<double>(component_indices.size(), 0.0));
    for (size_t i = 0; i < component_indices.size(); i++) {
        const Grid& component = components[static_cast<size_t>(component_indices[i])];
        for (size_t row = 0; row < sample_count; row++) {
            double sum = 0.0;
            for (size_t column = 0; column < sample_count; column++) {
                sum += component[row][column] * py[column];
            }
            result[row][i] = sum * variance[i];
        }
    }
    return result;
}

std::vector<double> direct_fixed_effects(const Grid& inverse_xt_vx,
                                         const Grid& inverse_vx,
                                         const std::vector<double>& phenotype) {
    const size_t coefficient_count = inverse_xt_vx.size();
    const size_t sample_count = phenotype.size();
    std::vector<double> xt_phenotype(coefficient_count, 0.0);
    for (size_t i = 0; i < coefficient_count; i++) {
        for (size_t row = 0; row < sample_count; row++) {
            xt_phenotype[i] += inverse_vx[row][i] * phenotype[row];
        }
    }
    std::vector<double> result(coefficient_count, 0.0);
    for (size_t i = 0; i < coefficient_count; i++) {
        for (size_t j = 0; j < coefficient_count; j++) {
            result[i] += inverse_xt_vx[i][j] * xt_phenotype[j];
        }
    }
    return result;
}

struct DirectCrossValidation {
    std::vector<double> fixed_effects_;
    Grid b_blups_;
    Grid cv_blups_;
};

// Every intermediate of the leave-one-out formulas, assembled by explicit
// loops: xt = inverseXtVX * inverseVX^T, the projection diagonal, the fixed
// effects, the centered residual and each leave-one-out BLUP column.
DirectCrossValidation direct_cross_validation(
    const std::vector<Grid>& components, const std::vector<int>& component_indices,
    const Grid& inverse_v, const Grid& inverse_vx, const Grid& inverse_xt_vx,
    const Grid& covariates, const std::vector<double>& phenotype,
    const std::vector<double>& variance) {
    const size_t sample_count = phenotype.size();
    const size_t coefficient_count = inverse_xt_vx.size();
    const size_t component_count = component_indices.size();

    Grid xt(coefficient_count, std::vector<double>(sample_count, 0.0));
    for (size_t i = 0; i < coefficient_count; i++) {
        for (size_t column = 0; column < sample_count; column++) {
            for (size_t k = 0; k < coefficient_count; k++) {
                xt[i][column] += inverse_xt_vx[i][k] * inverse_vx[column][k];
            }
        }
    }

    DirectCrossValidation result;
    result.fixed_effects_.assign(coefficient_count, 0.0);
    for (size_t i = 0; i < coefficient_count; i++) {
        for (size_t column = 0; column < sample_count; column++) {
            result.fixed_effects_[i] += xt[i][column] * phenotype[column];
        }
    }

    Grid x_projection(sample_count, std::vector<double>(sample_count, 0.0));
    for (size_t row = 0; row < sample_count; row++) {
        for (size_t i = 0; i < sample_count; i++) {
            for (size_t k = 0; k < coefficient_count; k++) {
                x_projection[row][i] += covariates[row][k] * xt[k][i];
            }
        }
    }

    std::vector<double> projection_diagonal(sample_count, 0.0);
    std::vector<double> fixed_effect_prediction(sample_count, 0.0);
    std::vector<double> leave_one_out_prediction(sample_count, 0.0);
    std::vector<double> residual(sample_count, 0.0);
    for (size_t row = 0; row < sample_count; row++) {
        projection_diagonal[row] = x_projection[row][row];
        for (size_t column = 0; column < sample_count; column++) {
            fixed_effect_prediction[row] += x_projection[row][column] * phenotype[column];
        }
        leave_one_out_prediction[row] =
            (fixed_effect_prediction[row] - projection_diagonal[row] * phenotype[row]) /
            (1.0 - projection_diagonal[row]);
        residual[row] = phenotype[row] - leave_one_out_prediction[row];
    }
    double mean = 0.0;
    for (double value : residual) mean += value;
    mean /= static_cast<double>(sample_count);
    std::vector<double> centered(sample_count, 0.0);
    for (size_t row = 0; row < sample_count; row++) centered[row] = residual[row] - mean;

    std::vector<double> base(sample_count, 0.0);
    for (size_t row = 0; row < sample_count; row++) {
        for (size_t column = 0; column < sample_count; column++) {
            base[row] += inverse_v[row][column] * centered[column];
        }
    }

    result.b_blups_.assign(sample_count, std::vector<double>(component_count, 0.0));
    result.cv_blups_.assign(sample_count, std::vector<double>(component_count, 0.0));
    for (size_t i = 0; i < component_count; i++) {
        const Grid& component = components[static_cast<size_t>(component_indices[i])];
        for (size_t row = 0; row < sample_count; row++) {
            result.b_blups_[row][i] = base[row] * variance[i];
        }
        std::vector<double> blup(sample_count, 0.0);
        for (size_t row = 0; row < sample_count; row++) {
            for (size_t column = 0; column < sample_count; column++) {
                blup[row] += component[row][column] * result.b_blups_[column][i];
            }
        }
        std::vector<double> diagonal(sample_count, 0.0);
        for (size_t column = 0; column < sample_count; column++) {
            double product = 0.0;
            for (size_t row = 0; row < sample_count; row++) {
                product += component[row][column] * inverse_v[row][column];
            }
            diagonal[column] = product * variance[i];
        }
        for (size_t row = 0; row < sample_count; row++) {
            result.cv_blups_[row][i] =
                (blup[row] - diagonal[row] * centered[row]) / (1.0 - diagonal[row]);
        }
    }
    return result;
}

template <typename Scalar>
bool check_matrix(const Matrix<Scalar>& actual, const Grid& expected,
                  double tolerance, const char* message) {
    if (static_cast<int>(expected.size()) != actual.rows() ||
        static_cast<int>(expected[0].size()) != actual.cols()) {
        std::cerr << message << ": shape mismatch" << std::endl;
        return false;
    }
    for (int row = 0; row < actual.rows(); row++) {
        for (int column = 0; column < actual.cols(); column++) {
            if (!check_close(static_cast<double>(actual(row, column)),
                             expected[static_cast<size_t>(row)][static_cast<size_t>(column)],
                             tolerance, message)) return false;
        }
    }
    return true;
}

bool check_vector(const std::vector<double>& actual, const std::vector<double>& expected,
                  double tolerance, const char* message) {
    if (actual.size() != expected.size()) {
        std::cerr << message << ": size mismatch" << std::endl;
        return false;
    }
    for (size_t i = 0; i < actual.size(); i++) {
        if (!check_close(actual[i], expected[i], tolerance, message)) return false;
    }
    return true;
}

// Four components with selected indices {2, 0}; the two decoys hold values an
// order of magnitude larger, so a positional lookup would show immediately.
std::vector<int> selected_indices() {
    return {2, 0};
}

template <typename Scalar>
std::vector<Matrix<Scalar>> dense_components(int size) {
    std::vector<Matrix<Scalar>> components;
    components.push_back(make_component<Scalar>(size, 0.30, 0.05));
    components.push_back(make_component<Scalar>(size, 9.00, 1.50));
    components.push_back(make_component<Scalar>(size, 0.55, 0.08));
    components.push_back(make_component<Scalar>(size, 17.0, 2.50));
    return components;
}

template <typename Scalar>
bool test_dense_random_effects(double tolerance) {
    const int sample_count = 6;
    const std::vector<Matrix<Scalar>> components = dense_components<Scalar>(sample_count);
    const std::vector<int> indices = selected_indices();

    Vector<Scalar> py(sample_count);
    py << static_cast<Scalar>(0.5), static_cast<Scalar>(-0.3),
        static_cast<Scalar>(0.8), static_cast<Scalar>(0.1),
        static_cast<Scalar>(-0.6), static_cast<Scalar>(0.2);
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.4), static_cast<Scalar>(0.7);

    const Matrix<Scalar> actual =
        reml_prediction::random_effects(components, indices, py, variance);
    if (!check(actual.rows() == sample_count && actual.cols() == 2,
               "dense random effects shape")) return false;

    const Grid expected = direct_random_effects(
        to_grid(components), indices, to_values(py), to_values(variance));
    return check_matrix(actual, expected, tolerance, "dense random effects value");
}

template <typename Scalar>
bool test_sparse_random_effects(double tolerance) {
    const int sample_count = 6;
    const std::vector<Matrix<Scalar>> dense = dense_components<Scalar>(sample_count);
    Components<Scalar> components;
    for (const Matrix<Scalar>& component : dense) components.push_back(make_sparse(component));
    const std::vector<int> indices = selected_indices();

    Vector<Scalar> py(sample_count);
    py << static_cast<Scalar>(0.5), static_cast<Scalar>(-0.3),
        static_cast<Scalar>(0.8), static_cast<Scalar>(0.1),
        static_cast<Scalar>(-0.6), static_cast<Scalar>(0.2);
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.4), static_cast<Scalar>(0.7);

    const Matrix<Scalar> actual =
        reml_prediction::random_effects(components, indices, py, variance);
    if (!check(actual.rows() == sample_count && actual.cols() == 2,
               "sparse random effects shape")) return false;

    const Grid expected = direct_random_effects(
        to_grid(components), indices, to_values(py), to_values(variance));
    return check_matrix(actual, expected, tolerance, "sparse random effects value");
}

template <typename Scalar>
bool test_fixed_effects(double tolerance) {
    const Matrix<Scalar> inverse_xt_vx = make_matrix<Scalar>(
        {{0.050, 0.010, 0.000},
         {0.010, 0.040, 0.005},
         {0.000, 0.005, 0.060}});
    const Matrix<Scalar> inverse_vx = make_matrix<Scalar>(
        {{0.03, 0.10, -0.02},
         {-0.01, 0.04, 0.05},
         {0.02, -0.03, 0.06},
         {0.05, 0.01, 0.00},
         {-0.04, 0.02, 0.03},
         {0.01, -0.05, 0.04}});
    Vector<Scalar> phenotype(6);
    phenotype << static_cast<Scalar>(0.4), static_cast<Scalar>(-0.2),
        static_cast<Scalar>(1.1), static_cast<Scalar>(0.3),
        static_cast<Scalar>(-0.7), static_cast<Scalar>(0.5);

    const Vector<Scalar> actual =
        reml_prediction::fixed_effects(inverse_xt_vx, inverse_vx, phenotype);
    if (!check(actual.size() == 3, "fixed effects shape")) return false;

    const std::vector<double> expected =
        direct_fixed_effects(to_grid(inverse_xt_vx), to_grid(inverse_vx), to_values(phenotype));
    return check_vector(to_values(actual), expected, tolerance, "fixed effects value");
}

template <typename Scalar>
bool test_cross_validated_blup(double tolerance) {
    const int sample_count = 7;
    const std::vector<Matrix<Scalar>> components = dense_components<Scalar>(sample_count);
    const std::vector<int> indices = selected_indices();

    const Matrix<Scalar> covariates = make_matrix<Scalar>(
        {{1.0, -1.5, 0.5},
         {1.0, -0.5, -1.0},
         {1.0, 0.0, 0.7},
         {1.0, 0.8, -0.3},
         {1.0, 1.2, 1.1},
         {1.0, -1.1, 0.2},
         {1.0, 0.3, -0.6}});
    Vector<Scalar> phenotype(sample_count);
    phenotype << static_cast<Scalar>(0.9), static_cast<Scalar>(-0.4),
        static_cast<Scalar>(0.2), static_cast<Scalar>(1.3),
        static_cast<Scalar>(-0.8), static_cast<Scalar>(0.1),
        static_cast<Scalar>(0.6);

    const Matrix<Scalar> inverse_vx = make_matrix<Scalar>(
        {{0.02, 0.01, -0.03},
         {-0.01, 0.04, 0.02},
         {0.03, -0.02, 0.01},
         {0.00, 0.03, -0.01},
         {-0.02, 0.01, 0.04},
         {0.01, -0.04, 0.02},
         {0.04, 0.02, -0.02}});
    const Matrix<Scalar> inverse_xt_vx = make_matrix<Scalar>(
        {{0.05, 0.002, -0.001},
         {0.002, 0.04, 0.001},
         {-0.001, 0.001, 0.06}});

    Matrix<Scalar> inverse_v(sample_count, sample_count);
    for (int row = 0; row < sample_count; row++) {
        for (int column = 0; column < sample_count; column++) {
            const double entry = row == column
                                     ? 0.30 + 0.02 * row
                                     : 0.02 / (1.0 + std::abs(row - column));
            inverse_v(row, column) = static_cast<Scalar>(entry);
        }
    }
    Vector<Scalar> variance(2);
    variance << static_cast<Scalar>(0.45), static_cast<Scalar>(0.65);

    const reml_prediction::CrossValidatedBlup<Scalar> actual =
        reml_prediction::cross_validated_blup(components, indices, inverse_v, inverse_vx,
                                              inverse_xt_vx, covariates, phenotype, variance);
    if (!check(actual.fixed_effects_.size() == 3, "cv fixed effects shape")) return false;
    if (!check(actual.b_blups_.rows() == sample_count && actual.b_blups_.cols() == 2,
               "cv bBlups shape")) return false;
    if (!check(actual.cv_blups_.rows() == sample_count && actual.cv_blups_.cols() == 2,
               "cv cvBlups shape")) return false;

    const DirectCrossValidation expected =
        direct_cross_validation(to_grid(components), indices, to_grid(inverse_v),
                                to_grid(inverse_vx), to_grid(inverse_xt_vx),
                                to_grid(covariates), to_values(phenotype),
                                to_values(variance));
    if (!check_vector(to_values(actual.fixed_effects_), expected.fixed_effects_,
                      tolerance, "cv fixed effects value")) return false;
    if (!check_matrix(actual.b_blups_, expected.b_blups_, tolerance,
                      "cv bBlups value")) return false;
    return check_matrix(actual.cv_blups_, expected.cv_blups_, tolerance,
                        "cv cvBlups value");
}

} // namespace

int main() {
    bool ok = true;
    ok = test_dense_random_effects<float>(1e-5) && ok;
    ok = test_dense_random_effects<double>(1e-12) && ok;
    ok = test_sparse_random_effects<float>(1e-5) && ok;
    ok = test_sparse_random_effects<double>(1e-12) && ok;
    ok = test_fixed_effects<float>(1e-5) && ok;
    ok = test_fixed_effects<double>(1e-12) && ok;
    ok = test_cross_validated_blup<float>(1e-5) && ok;
    ok = test_cross_validated_blup<double>(1e-12) && ok;
    return ok ? 0 : 1;
}
