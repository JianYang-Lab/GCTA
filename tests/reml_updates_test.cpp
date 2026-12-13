#include "analysis/reml/REMLInformation.h"
#include "analysis/reml/REMLUpdates.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
using Matrix = reml_updates::Matrix<Scalar>;

template <typename Scalar>
using Vector = reml_updates::Vector<Scalar>;

template <typename Scalar>
using Sparse = reml_updates::Sparse<Scalar>;

template <typename Scalar>
using Components = reml_updates::Components<Scalar>;

template <typename Scalar>
Matrix<Scalar> make_matrix(std::initializer_list<std::initializer_list<double>> rows) {
    const auto row_count = static_cast<int>(rows.size());
    const int column_count = row_count == 0 ? 0 : static_cast<int>(rows.begin()->size());
    Matrix<Scalar> result(row_count, column_count);
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double value : values) result(row, column++) = static_cast<Scalar>(value);
        row++;
    }
    return result;
}

bool check_close(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << message << ": " << actual << " != " << expected << std::endl;
    return false;
}

template <typename Scalar>
bool check_vector(const Vector<Scalar>& actual, const Vector<Scalar>& expected,
                  double tolerance, const char* label) {
    if (!check(actual.size() == expected.size(), "vector dimensions differ")) return false;
    const int num_values = static_cast<int>(actual.size());
    for (int i = 0; i < num_values; i++) {
        if (!check_close(static_cast<double>(actual[i]),
                         static_cast<double>(expected[i]), tolerance, label)) {
            std::cerr << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool check_exact(const Vector<Scalar>& actual, const Vector<Scalar>& expected,
                 const char* label) {
    if (!check(actual.size() == expected.size(), "vector dimensions differ")) return false;
    const int num_values = static_cast<int>(actual.size());
    for (int i = 0; i < num_values; i++) {
        if (!check(actual[i] == expected[i], label)) {
            std::cerr << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool check_matrix(const Matrix<Scalar>& actual, const Matrix<Scalar>& expected,
                  double tolerance, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            if (!check_close(static_cast<double>(actual(i, j)),
                             static_cast<double>(expected(i, j)), tolerance, label)) {
                std::cerr << " at " << i << "," << j << std::endl;
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool check_matrix_exact(const Matrix<Scalar>& actual, const Matrix<Scalar>& expected,
                        const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "matrix dimensions differ")) return false;
    for (int i = 0; i < actual.rows(); i++) {
        for (int j = 0; j < actual.cols(); j++) {
            if (!check(actual(i, j) == expected(i, j), label)) {
                std::cerr << " at " << i << "," << j << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool check_different(double left, double right, double margin, const char* message) {
    if (std::abs(left - right) > margin) return true;
    std::cerr << message << ": " << left << " is too close to " << right << std::endl;
    return false;
}

// Four symmetric, non-diagonal relatedness matrices. Index 1 is a decoy that
// is not part of the reduced models below.
template <typename Scalar>
std::vector<Matrix<Scalar>> make_components() {
    return {
        make_matrix<Scalar>({{1.0, 0.2, 0.1, 0.0},
                             {0.2, 0.8, 0.3, 0.1},
                             {0.1, 0.3, 1.1, -0.2},
                             {0.0, 0.1, -0.2, 0.9}}),
        make_matrix<Scalar>({{3.0, 0.5, -0.4, 0.2},
                             {0.5, 2.5, 0.1, -0.3},
                             {-0.4, 0.1, 3.2, 0.6},
                             {0.2, -0.3, 0.6, 2.8}}),
        make_matrix<Scalar>({{0.5, -0.1, 0.2, 0.3},
                             {-0.1, 0.6, 0.0, -0.2},
                             {0.2, 0.0, 0.4, 0.1},
                             {0.3, -0.2, 0.1, 0.7}}),
        make_matrix<Scalar>({{1.4, 0.6, 0.0, -0.5},
                             {0.6, 1.2, -0.3, 0.2},
                             {0.0, -0.3, 1.6, 0.4},
                             {-0.5, 0.2, 0.4, 1.0}})};
}

// Symmetric positive-definite projection. It is non-diagonal so that neither
// Py nor the information products can be reproduced by an elementwise shortcut.
template <typename Scalar>
Matrix<Scalar> make_projection() {
    return make_matrix<Scalar>({{1.2, 0.2, 0.1, 0.0},
                                {0.2, 0.9, 0.3, 0.1},
                                {0.1, 0.3, 1.1, -0.2},
                                {0.0, 0.1, -0.2, 1.0}});
}

template <typename Scalar>
Vector<Scalar> make_phenotype() {
    Vector<Scalar> result(4);
    result << static_cast<Scalar>(0.7), static_cast<Scalar>(-0.4),
        static_cast<Scalar>(1.1), static_cast<Scalar>(0.2);
    return result;
}

template <typename Scalar>
Components<Scalar> make_sparse_components(
    const std::vector<Matrix<Scalar>>& components) {
    Components<Scalar> sparse;
    sparse.reserve(components.size());
    for (const Matrix<Scalar>& component : components) {
        Sparse<Scalar> matrix(component.sparseView());
        sparse.push_back(matrix);
    }
    return sparse;
}

template <typename Scalar>
Vector<Scalar> make_previous_variance() {
    Vector<Scalar> result(3);
    result << static_cast<Scalar>(0.6), static_cast<Scalar>(0.35),
        static_cast<Scalar>(0.25);
    return result;
}

// Independent oracles below use explicit matrix products instead of the
// component-wise accumulation and OpenMP loops of the production routines.

template <typename Scalar>
Vector<Scalar> oracle_py(const Matrix<Scalar>& projection,
                         const Vector<Scalar>& phenotype) {
    return projection * phenotype;
}

template <typename Scalar, typename Components>
Vector<Scalar> oracle_scores(const Matrix<Scalar>& projection,
                             const Vector<Scalar>& phenotype,
                             const Components& components,
                             const std::vector<int>& component_indices) {
    const Vector<Scalar> py = oracle_py(projection, phenotype);
    Vector<Scalar> scores(static_cast<int>(component_indices.size()));
    for (std::size_t i = 0; i < component_indices.size(); i++) {
        const Vector<Scalar> weighted = components[component_indices[i]] * py;
        scores(i) = py.dot(weighted);
    }
    return scores;
}

template <typename Scalar, typename Components>
Vector<Scalar> oracle_traces(const Matrix<Scalar>& projection,
                             const Components& components,
                             const std::vector<int>& component_indices) {
    Vector<Scalar> traces(static_cast<int>(component_indices.size()));
    for (std::size_t i = 0; i < component_indices.size(); i++) {
        traces(i) = (projection * components[component_indices[i]]).trace();
    }
    return traces;
}

template <typename Scalar, typename Components>
Vector<Scalar> oracle_expectation_maximization(
    const Matrix<Scalar>& projection,
    const Vector<Scalar>& phenotype,
    const Components& components,
    const std::vector<int>& component_indices,
    const Vector<Scalar>& previous_variance,
    int sample_count) {
    const Vector<Scalar> py = oracle_py(projection, phenotype);
    Vector<Scalar> expected(static_cast<int>(component_indices.size()));
    for (std::size_t i = 0; i < component_indices.size(); i++) {
        const Scalar trace = (projection * components[component_indices[i]]).trace();
        const Vector<Scalar> weighted = components[component_indices[i]] * py;
        const Scalar score = py.dot(weighted);
        const Scalar previous = previous_variance(i);
        expected(i) = previous - previous * previous * (trace - score) / sample_count;
    }
    return expected;
}

template <typename Scalar, typename Components>
Matrix<Scalar> oracle_average_information_products(
    const Matrix<Scalar>& projection,
    const Vector<Scalar>& phenotype,
    const Components& components,
    const std::vector<int>& component_indices) {
    const Vector<Scalar> py = oracle_py(projection, phenotype);
    Matrix<Scalar> products(projection.rows(),
                            static_cast<int>(component_indices.size()));
    for (std::size_t i = 0; i < component_indices.size(); i++) {
        products.col(i) = components[component_indices[i]] * py;
    }
    return products;
}

// The adapter contracts APy_i' * P * APy_j and halves it; build that matrix
// explicitly from the APy columns in oracle order.
template <typename Scalar>
Matrix<Scalar> oracle_average_information(const Matrix<Scalar>& projection,
                                          const Matrix<Scalar>& a_py) {
    const Matrix<Scalar> weighted = projection * a_py;
    return static_cast<Scalar>(0.5) * (a_py.transpose() * weighted);
}

template <typename Scalar, typename Components>
Vector<Scalar> oracle_average_information_gradient(
    const Matrix<Scalar>& projection,
    const Vector<Scalar>& phenotype,
    const Components& components,
    const std::vector<int>& component_indices) {
    const Vector<Scalar> scores =
        oracle_scores(projection, phenotype, components, component_indices);
    const Vector<Scalar> traces =
        oracle_traces(projection, components, component_indices);
    return -static_cast<Scalar>(0.5) * (traces - scores);
}

template <typename Scalar>
Vector<Scalar> oracle_update(const Vector<Scalar>& previous_variance,
                             const Vector<Scalar>& delta,
                             bool damped) {
    const Scalar step = damped ? static_cast<Scalar>(0.316) : static_cast<Scalar>(1.0);
    return previous_variance + step * delta;
}

// Raw Fisher information: trace(PA_i * PA_j) without the halving of the
// average-information matrix.
template <typename Scalar, typename Components>
Matrix<Scalar> oracle_fisher_information(const Matrix<Scalar>& projection,
                                         const Components& components,
                                         const std::vector<int>& component_indices) {
    const auto component_count = static_cast<int>(component_indices.size());
    std::vector<Matrix<Scalar>> products;
    products.reserve(component_indices.size());
    for (int index : component_indices) products.push_back(projection * components[index]);

    Matrix<Scalar> information(component_count, component_count);
    for (int i = 0; i < component_count; i++) {
        for (int j = 0; j < component_count; j++) {
            information(i, j) = (products[i] * products[j]).trace();
        }
    }
    return information;
}

template <typename Scalar, typename Components>
Vector<Scalar> oracle_fisher_update(const Matrix<Scalar>& projection,
                                    const Vector<Scalar>& phenotype,
                                    const Components& components,
                                    const std::vector<int>& component_indices) {
    const Matrix<Scalar> information =
        oracle_fisher_information(projection, components, component_indices);
    const Vector<Scalar> scores =
        oracle_scores(projection, phenotype, components, component_indices);
    return information.inverse() * scores;
}

template <typename Scalar>
bool test_dense_expectation_maximization(double tolerance) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    const Matrix<Scalar> projection = make_projection<Scalar>();
    const Vector<Scalar> phenotype = make_phenotype<Scalar>();
    const Vector<Scalar> previous_variance = make_previous_variance<Scalar>();
    const auto sample_count = static_cast<int>(projection.cols());

    if (!check(projection.llt().info() == Eigen::Success,
               "dense projection fixture is not positive definite")) return false;

    const std::vector<int> reduced{0, 2};
    const Vector<Scalar> expected = oracle_expectation_maximization(
        projection, phenotype, components, reduced, previous_variance, sample_count);
    Vector<Scalar> py;
    Vector<Scalar> updated;
    reml_updates::expectation_maximization(projection, phenotype, components, reduced,
                                           previous_variance, sample_count, py, updated);
    if (!check_vector(py, oracle_py(projection, phenotype), tolerance,
                      "dense EM Py differs")) return false;
    if (!check_vector(updated, expected, tolerance, "dense EM update differs")) return false;

    // Including the decoy instead of component 2 must change the second update
    // materially, so a hard-coded or misindexed component cannot pass.
    const Vector<Scalar> decoy =
        oracle_expectation_maximization(projection, phenotype, components,
                                        std::vector<int>{0, 1}, previous_variance,
                                        sample_count);
    if (!check_different(static_cast<double>(expected[1]),
                         static_cast<double>(decoy[1]), 0.1,
                         "dense EM fixture cannot distinguish decoy 1")) return false;

    const std::vector<int> ordered{2, 0, 3};
    const Vector<Scalar> ordered_expected = oracle_expectation_maximization(
        projection, phenotype, components, ordered, previous_variance, sample_count);
    reml_updates::expectation_maximization(projection, phenotype, components, ordered,
                                           previous_variance, sample_count, py, updated);
    if (!check_vector(updated, ordered_expected, tolerance,
                      "dense EM ordered update differs")) return false;
    // Out-of-order slot 0 must report component 2, not component 0.
    if (!check_different(static_cast<double>(ordered_expected[0]),
                         static_cast<double>(expected[0]), 0.05,
                         "dense EM fixture cannot distinguish component order")) return false;
    return true;
}

template <typename Scalar>
bool test_sparse_expectation_maximization(double tolerance) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    const Components<Scalar> sparse_components =
        make_sparse_components(components);
    const Matrix<Scalar> projection = make_projection<Scalar>();
    const Vector<Scalar> phenotype = make_phenotype<Scalar>();
    const Vector<Scalar> previous_variance = make_previous_variance<Scalar>();
    const auto sample_count = static_cast<int>(projection.cols());

    const std::vector<int> reduced{0, 2};
    const Vector<Scalar> expected = oracle_expectation_maximization(
        projection, phenotype, sparse_components, reduced, previous_variance, sample_count);
    Vector<Scalar> py;
    Vector<Scalar> updated;
    reml_updates::expectation_maximization(projection, phenotype, sparse_components,
                                           reduced, previous_variance, sample_count,
                                           py, updated);
    if (!check_vector(py, oracle_py(projection, phenotype), tolerance,
                      "sparse EM Py differs")) return false;
    if (!check_vector(updated, expected, tolerance, "sparse EM update differs")) return false;

    const Vector<Scalar> decoy =
        oracle_expectation_maximization(projection, phenotype, sparse_components,
                                        std::vector<int>{0, 1}, previous_variance,
                                        sample_count);
    if (!check_different(static_cast<double>(expected[1]),
                         static_cast<double>(decoy[1]), 0.1,
                         "sparse EM fixture cannot distinguish decoy 1")) return false;

    const std::vector<int> ordered{2, 0, 3};
    const Vector<Scalar> ordered_expected = oracle_expectation_maximization(
        projection, phenotype, sparse_components, ordered, previous_variance, sample_count);
    reml_updates::expectation_maximization(projection, phenotype, sparse_components,
                                           ordered, previous_variance, sample_count,
                                           py, updated);
    if (!check_vector(updated, ordered_expected, tolerance,
                      "sparse EM ordered update differs")) return false;
    if (!check_different(static_cast<double>(ordered_expected[0]),
                         static_cast<double>(expected[0]), 0.05,
                         "sparse EM fixture cannot distinguish component order")) return false;
    return true;
}

// The EM score is a dot product over the component's column products. Its
// reduction must match the pinned baseline's SSE2 grouping: these diagonal
// values make an AVX2 four-lane reduction produce a different score, and the
// expected update is the baseline build's exact result.
bool test_sparse_expectation_reduction() {
    constexpr int SIZE = 16;
    const double diagonal[SIZE] = {
        0x1.c92d8801f6e51p+12, 0x1.be14297ba86c5p+12, 0x1.5f85c718c200bp+12,
        -0x1.e1ad425f32cc1p+9, 0x1.bbce9a7e47649p+12, -0x1.839f599865963p+12,
        0x1.7be0199e3c587p+12, -0x1.e4bc3b094b111p+8, 0x1.1ce5a75f4e265p+11,
        -0x1.88486bad0b0fdp+12, -0x1.0b08c3b45fcc5p+10, -0x1.bfc18f02d52ddp+12,
        0x1.82ef61c80e3f2p+9, 0x1.e7f9c1e7d989fp+12, 0x1.5021c7f2966d1p+11,
        0x1.dd2eba3bdef21p+10};

    Matrix<double> projection = Matrix<double>::Zero(SIZE, SIZE);
    for (int index = 0; index < SIZE; index++) projection(index, index) = diagonal[index];
    Sparse<double> component(SIZE, SIZE);
    component.setIdentity();
    Components<double> components;
    components.push_back(component);
    const Vector<double> phenotype = Vector<double>::Ones(SIZE);
    Vector<double> previous_variance(1);
    previous_variance(0) = 0.6;

    Vector<double> py;
    Vector<double> updated;
    reml_updates::expectation_maximization(projection, phenotype, components, {0},
                                           previous_variance, SIZE, py, updated);
    const double expected = 0x1.28ff40e9d2ce7p+23;
    return check(updated.size() == 1 && updated[0] == expected,
                 "sparse EM score does not use the baseline two-lane reduction");
}

template <typename Scalar>
bool test_dense_average_information(double tolerance) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    const Matrix<Scalar> projection = make_projection<Scalar>();
    const Vector<Scalar> phenotype = make_phenotype<Scalar>();
    const Vector<Scalar> previous_variance = make_previous_variance<Scalar>();
    const Vector<Scalar> expected_py = oracle_py(projection, phenotype);

    const std::vector<int> reduced{0, 2};
    const Matrix<Scalar> a_py =
        oracle_average_information_products(projection, phenotype, components, reduced);
    const Matrix<Scalar> information = oracle_average_information(projection, a_py);
    const Matrix<Scalar> expected_inverse = information.inverse();
    const Vector<Scalar> gradient = oracle_average_information_gradient(
        projection, phenotype, components, reduced);
    const Vector<Scalar> delta = expected_inverse * gradient;
    const Vector<Scalar> damped = oracle_update(previous_variance, delta, true);
    const Vector<Scalar> undamped = oracle_update(previous_variance, delta, false);

    double damping_gap = 0.0;
    const int num_components = static_cast<int>(delta.size());
    for (int i = 0; i < num_components; i++) {
        damping_gap = std::max(damping_gap,
                               std::abs(static_cast<double>(damped[i] - undamped[i])));
    }
    if (!check(damping_gap > 0.2, "dense AI fixture damping gap is too small")) {
        return false;
    }

    Matrix<Scalar> hi(2, 2);
    Vector<Scalar> py;
    Vector<Scalar> updated;
    if (!check(reml_updates::average_information(projection, phenotype, components,
                                                 reduced, previous_variance, 1000.0, 0, hi, py, updated),
               "dense AI damped update failed")) return false;
    if (!check_vector(py, expected_py, tolerance, "dense AI Py differs")) return false;
    if (!check_matrix(hi, expected_inverse, tolerance,
                      "dense AI damped Hi differs")) return false;
    if (!check_vector(updated, damped, tolerance,
                      "dense AI damped update differs")) return false;
    // The update must be the damped one, not the full Newton step.
    if (!check_different(static_cast<double>(updated[1]),
                         static_cast<double>(undamped[1]), 0.2,
                         "dense AI damping was not applied")) return false;

    if (!check(reml_updates::average_information(projection, phenotype, components,
                                                 reduced, previous_variance, 0.5, 0, hi, py, updated),
               "dense AI undamped update failed")) return false;
    if (!check_vector(updated, undamped, tolerance,
                      "dense AI undamped update differs")) return false;
    if (!check_different(static_cast<double>(updated[1]),
                         static_cast<double>(damped[1]), 0.2,
                         "dense AI damping was applied for dlogL <= 1")) return false;

    // Using decoy component 1 in the second slot changes the update materially.
    const std::vector<int> with_decoy{0, 1};
    const Matrix<Scalar> decoy_a_py =
        oracle_average_information_products(projection, phenotype, components, with_decoy);
    const Vector<Scalar> decoy_delta =
        oracle_average_information(projection, decoy_a_py).inverse() * oracle_average_information_gradient(projection, phenotype, components, with_decoy);
    const Vector<Scalar> decoy_update =
        oracle_update(previous_variance, decoy_delta, true);
    if (!check_different(static_cast<double>(damped[1]),
                         static_cast<double>(decoy_update[1]), 0.2,
                         "dense AI fixture cannot distinguish decoy 1")) return false;

    // Non-contiguous, out-of-order components: slot 0 must report component 2.
    const std::vector<int> ordered{2, 0, 3};
    const Matrix<Scalar> ordered_a_py =
        oracle_average_information_products(projection, phenotype, components, ordered);
    const Matrix<Scalar> ordered_information =
        oracle_average_information(projection, ordered_a_py);
    const Matrix<Scalar> ordered_inverse = ordered_information.inverse();
    const Vector<Scalar> ordered_gradient = oracle_average_information_gradient(
        projection, phenotype, components, ordered);
    const Vector<Scalar> ordered_delta = ordered_inverse * ordered_gradient;
    const Vector<Scalar> ordered_expected =
        oracle_update(previous_variance, ordered_delta, true);
    if (!check(reml_updates::average_information(projection, phenotype, components,
                                                 ordered, previous_variance, 1000.0, 0, hi, py, updated),
               "dense AI ordered update failed")) return false;
    if (!check_vector(updated, ordered_expected, tolerance,
                      "dense AI ordered update differs")) return false;
    if (!check_matrix(hi, ordered_inverse, tolerance,
                      "dense AI ordered Hi differs")) return false;

    const std::vector<int> reference_order{0, 2, 3};
    const Vector<Scalar> reference_delta =
        oracle_average_information(projection,
                                   oracle_average_information_products(projection, phenotype, components,
                                                                       reference_order))
            .inverse() *
        oracle_average_information_gradient(projection, phenotype, components,
                                            reference_order);
    const Vector<Scalar> reference_update =
        oracle_update(previous_variance, reference_delta, true);
    if (!check_different(static_cast<double>(ordered_expected[0]),
                         static_cast<double>(reference_update[0]), 0.2,
                         "dense AI fixture cannot distinguish component order")) return false;
    return true;
}

template <typename Scalar>
bool test_sparse_average_information(double tolerance) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    const Components<Scalar> sparse_components =
        make_sparse_components(components);
    const Matrix<Scalar> projection = make_projection<Scalar>();
    const Vector<Scalar> phenotype = make_phenotype<Scalar>();
    const Vector<Scalar> previous_variance = make_previous_variance<Scalar>();
    const Vector<Scalar> expected_py = oracle_py(projection, phenotype);

    const std::vector<int> reduced{0, 2};
    const Matrix<Scalar> a_py = oracle_average_information_products(
        projection, phenotype, sparse_components, reduced);
    const Matrix<Scalar> expected_inverse = oracle_average_information(projection, a_py).inverse();
    const Vector<Scalar> gradient = oracle_average_information_gradient(
        projection, phenotype, sparse_components, reduced);
    const Vector<Scalar> delta = expected_inverse * gradient;
    const Vector<Scalar> damped = oracle_update(previous_variance, delta, true);
    const Vector<Scalar> undamped = oracle_update(previous_variance, delta, false);

    Matrix<Scalar> hi(2, 2);
    Vector<Scalar> py;
    Vector<Scalar> updated;
    if (!check(reml_updates::average_information(projection, phenotype, sparse_components,
                                                 reduced, previous_variance, 1000.0, 0, hi, py, updated),
               "sparse AI damped update failed")) return false;
    if (!check_vector(py, expected_py, tolerance, "sparse AI Py differs")) return false;
    if (!check_matrix(hi, expected_inverse, tolerance,
                      "sparse AI damped Hi differs")) return false;
    if (!check_vector(updated, damped, tolerance,
                      "sparse AI damped update differs")) return false;
    if (!check_different(static_cast<double>(updated[1]),
                         static_cast<double>(undamped[1]), 0.2,
                         "sparse AI damping was not applied")) return false;

    if (!check(reml_updates::average_information(projection, phenotype, sparse_components,
                                                 reduced, previous_variance, 0.5, 0, hi, py, updated),
               "sparse AI undamped update failed")) return false;
    if (!check_vector(updated, undamped, tolerance,
                      "sparse AI undamped update differs")) return false;
    if (!check_different(static_cast<double>(updated[1]),
                         static_cast<double>(damped[1]), 0.2,
                         "sparse AI damping was applied for dlogL <= 1")) return false;

    const std::vector<int> with_decoy{0, 1};
    const Vector<Scalar> decoy_delta =
        oracle_average_information(projection,
                                   oracle_average_information_products(projection, phenotype,
                                                                       sparse_components, with_decoy))
            .inverse() *
        oracle_average_information_gradient(projection, phenotype, sparse_components,
                                            with_decoy);
    const Vector<Scalar> decoy_update =
        oracle_update(previous_variance, decoy_delta, true);
    if (!check_different(static_cast<double>(damped[1]),
                         static_cast<double>(decoy_update[1]), 0.2,
                         "sparse AI fixture cannot distinguish decoy 1")) return false;

    const std::vector<int> ordered{2, 0, 3};
    const Matrix<Scalar> ordered_inverse = oracle_average_information(projection,
                                                                      oracle_average_information_products(projection, phenotype, sparse_components,
                                                                                                          ordered))
                                               .inverse();
    const Vector<Scalar> ordered_delta = ordered_inverse * oracle_average_information_gradient(projection, phenotype, sparse_components,
                                                                                               ordered);
    const Vector<Scalar> ordered_expected =
        oracle_update(previous_variance, ordered_delta, true);
    if (!check(reml_updates::average_information(projection, phenotype, sparse_components,
                                                 ordered, previous_variance, 1000.0, 0, hi, py, updated),
               "sparse AI ordered update failed")) return false;
    if (!check_vector(updated, ordered_expected, tolerance,
                      "sparse AI ordered update differs")) return false;
    if (!check_matrix(hi, ordered_inverse, tolerance,
                      "sparse AI ordered Hi differs")) return false;

    const std::vector<int> reference_order{0, 2, 3};
    const Vector<Scalar> reference_delta =
        oracle_average_information(projection,
                                   oracle_average_information_products(projection, phenotype, sparse_components,
                                                                       reference_order))
            .inverse() *
        oracle_average_information_gradient(projection, phenotype, sparse_components,
                                            reference_order);
    const Vector<Scalar> reference_update =
        oracle_update(previous_variance, reference_delta, true);
    if (!check_different(static_cast<double>(ordered_expected[0]),
                         static_cast<double>(reference_update[0]), 0.2,
                         "sparse AI fixture cannot distinguish component order")) return false;
    return true;
}

// Sparse matrix-vector products must not contract their per-column multiply-add
// on AVX2. These two terms come from the first differing bivariate AI product;
// sequential accumulation gives the baseline value, while FMA is one ULP larger.
bool test_sparse_average_information_product_contraction() {
    constexpr int SIZE = 2;
    const Matrix<double> projection = Matrix<double>::Identity(SIZE, SIZE);
    Sparse<double> component(SIZE, SIZE);
    component.insert(0, 0) = 0x1.f33b140000000p-5;
    component.insert(0, 1) = 0x1.49bb780000000p-5;
    component.makeCompressed();
    Components<double> components;
    components.push_back(component);
    Vector<double> phenotype(SIZE);
    phenotype << 0x1.2ac57bcd97987p+1, 0x1.1bcbcd817c756p+1;
    Vector<double> previous_variance(1);
    previous_variance(0) = 0.6;

    Matrix<double> hi;
    Vector<double> py;
    Vector<double> updated;
    if (!check(reml_updates::average_information(projection, phenotype, components, {0},
                                                 previous_variance, 0.5, 0, hi, py, updated),
               "sparse AI product fixture failed")) return false;
    const double expected = 0x1.2a94f7dcd0690p+5;
    return check(hi.rows() == 1 && hi.cols() == 1 && hi(0, 0) == expected,
                 "sparse AI product contracted the baseline multiply-add");
}

// The AI information reduces 128 column products. Match the baseline's exact
// two-lane dot grouping rather than the AVX2 four-lane reduction.
bool test_sparse_average_information_reduction() {
    constexpr int SIZE = 128;
    double diagonal[SIZE];
    unsigned long long state = 123456789;
    for (int index = 0; index < SIZE; index++) {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        diagonal[index] = 1.0 + static_cast<double>((state >> 11) & 0xfffff) / 1048576.0;
    }
    Matrix<double> projection = Matrix<double>::Zero(SIZE, SIZE);
    for (int index = 0; index < SIZE; index++) projection(index, index) = diagonal[index];
    Sparse<double> component(SIZE, SIZE);
    component.setIdentity();
    Components<double> components;
    components.push_back(component);
    const Vector<double> phenotype = Vector<double>::Ones(SIZE);
    Vector<double> previous_variance(1);
    previous_variance(0) = 0.6;

    Matrix<double> hi;
    Vector<double> py;
    Vector<double> updated;
    if (!check(reml_updates::average_information(projection, phenotype, components, {0},
                                                 previous_variance, 0.5, 0, hi, py, updated),
               "sparse AI reduction fixture failed")) return false;
    const double expected = 0x1.e5c533d2d0084p-9;
    return check(hi.rows() == 1 && hi.cols() == 1 && hi(0, 0) == expected,
                 "sparse AI information does not use the baseline dot reduction");
}

template <typename Scalar, typename Components>
bool check_fisher_scoring(const Matrix<Scalar>& projection,
                          const Vector<Scalar>& phenotype,
                          const Components& components,
                          const std::vector<int>& indices,
                          double tolerance) {
    const Matrix<Scalar> expected_information =
        oracle_fisher_information(projection, components, indices);
    const Matrix<Scalar> expected_inverse = expected_information.inverse();
    const Vector<Scalar> scores =
        oracle_scores(projection, phenotype, components, indices);
    const Vector<Scalar> expected_update = expected_inverse * scores;

    // Adapter-style sequence: reml_information builds and inverts the raw Fisher
    // information, then reml_updates applies it to the score vector.
    Matrix<Scalar> information;
    reml_information::fisher_information(projection, components, indices, information);
    if (!check(reml_information::invert(information, 0),
               "adapter-style Fisher inversion failed")) return false;
    if (!check_matrix(information, expected_inverse, tolerance,
                      "adapter-style Fisher inverse differs")) return false;
    const Matrix<Scalar> supplied = information;

    Vector<Scalar> py;
    Vector<Scalar> updated;
    reml_updates::fisher_scoring(projection, phenotype, components, indices,
                                 information, py, updated);
    if (!check_vector(py, oracle_py(projection, phenotype), tolerance,
                      "Fisher Py differs")) return false;
    if (!check_vector(updated, expected_update, tolerance,
                      "Fisher update differs")) return false;
    return check_matrix_exact(information, supplied,
                              "Fisher scoring modified the supplied inverse");
}

template <typename Scalar>
bool test_dense_fisher_scoring(double tolerance) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    const Matrix<Scalar> projection = make_projection<Scalar>();
    const Vector<Scalar> phenotype = make_phenotype<Scalar>();

    const std::vector<int> reduced{0, 2};
    if (!check_fisher_scoring(projection, phenotype, components, reduced, tolerance)) {
        return false;
    }
    const Vector<Scalar> expected = oracle_fisher_update(
        projection, phenotype, components, reduced);

    const std::vector<int> ordered{2, 0, 3};
    if (!check_fisher_scoring(projection, phenotype, components, ordered, tolerance)) {
        return false;
    }
    const Vector<Scalar> ordered_expected = oracle_fisher_update(
        projection, phenotype, components, ordered);
    const Vector<Scalar> reference_expected = oracle_fisher_update(
        projection, phenotype, components, std::vector<int>{0, 2, 3});
    if (!check_different(static_cast<double>(ordered_expected[0]),
                         static_cast<double>(reference_expected[0]), 0.3,
                         "dense Fisher fixture cannot distinguish component order")) {
        return false;
    }

    // Decoy guard: slot 0's update changes materially if component 1 replaces
    // component 2 in the information products.
    const Vector<Scalar> decoy_expected = oracle_fisher_update(
        projection, phenotype, components, std::vector<int>{0, 1});
    if (!check_different(static_cast<double>(expected[0]),
                         static_cast<double>(decoy_expected[0]), 0.3,
                         "dense Fisher fixture cannot distinguish decoy 1")) return false;
    return true;
}

template <typename Scalar>
bool test_sparse_fisher_scoring(double tolerance) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    const Components<Scalar> sparse_components =
        make_sparse_components(components);
    const Matrix<Scalar> projection = make_projection<Scalar>();
    const Vector<Scalar> phenotype = make_phenotype<Scalar>();

    const std::vector<int> reduced{0, 2};
    if (!check_fisher_scoring(projection, phenotype, sparse_components, reduced,
                              tolerance)) return false;
    const Vector<Scalar> expected = oracle_fisher_update(
        projection, phenotype, sparse_components, reduced);

    const std::vector<int> ordered{2, 0, 3};
    if (!check_fisher_scoring(projection, phenotype, sparse_components, ordered,
                              tolerance)) return false;
    const Vector<Scalar> ordered_expected = oracle_fisher_update(
        projection, phenotype, sparse_components, ordered);
    const Vector<Scalar> reference_expected = oracle_fisher_update(
        projection, phenotype, sparse_components, std::vector<int>{0, 2, 3});
    if (!check_different(static_cast<double>(ordered_expected[0]),
                         static_cast<double>(reference_expected[0]), 0.3,
                         "sparse Fisher fixture cannot distinguish component order")) {
        return false;
    }

    const Vector<Scalar> decoy_expected = oracle_fisher_update(
        projection, phenotype, sparse_components, std::vector<int>{0, 1});
    if (!check_different(static_cast<double>(expected[0]),
                         static_cast<double>(decoy_expected[0]), 0.3,
                         "sparse Fisher fixture cannot distinguish decoy 1")) return false;
    return true;
}

template <typename Scalar, typename Components>
bool check_singular_average_information(const Matrix<Scalar>& projection,
                                        const Vector<Scalar>& phenotype,
                                        const Components& components,
                                        const Vector<Scalar>& previous_variance,
                                        double tolerance) {
    // The last component is zero and is paired with component 0. Its APy
    // column is exactly zero, so the AI information is exactly singular.
    const std::vector<int> indices{0, static_cast<int>(components.size()) - 1};
    Vector<Scalar> py;
    Vector<Scalar> updated(2);
    updated << static_cast<Scalar>(123.0), static_cast<Scalar>(-45.0);
    const Vector<Scalar> sentinel = updated;

    Matrix<Scalar> hi;
    if (!check(!reml_updates::average_information(projection, phenotype, components,
                                                  indices, previous_variance, 1000.0, 0, hi, py, updated),
               "singular AI information was reported invertible")) return false;
    if (!check_exact(updated, sentinel,
                     "singular AI information modified the variance estimate")) {
        return false;
    }
    return check_vector(py, oracle_py(projection, phenotype), tolerance,
                        "singular AI Py differs");
}

template <typename Scalar>
bool test_singular_average_information(double tolerance) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    std::vector<Matrix<Scalar>> dense_components = components;
    dense_components.push_back(Matrix<Scalar>::Zero(4, 4));
    const Matrix<Scalar> projection = make_projection<Scalar>();
    const Vector<Scalar> phenotype = make_phenotype<Scalar>();
    const Vector<Scalar> previous_variance =
        make_previous_variance<Scalar>().head(2);

    if (!check_singular_average_information(projection, phenotype, dense_components,
                                            previous_variance, tolerance)) return false;

    const Components<Scalar> sparse_components =
        make_sparse_components(dense_components);
    return check_singular_average_information(projection, phenotype, sparse_components,
                                              previous_variance, tolerance);
}

template <typename Scalar>
bool run_all(double tolerance) {
    return test_dense_expectation_maximization<Scalar>(tolerance) &&
           test_sparse_expectation_maximization<Scalar>(tolerance) &&
           test_dense_average_information<Scalar>(tolerance) &&
           test_sparse_average_information<Scalar>(tolerance) &&
           test_dense_fisher_scoring<Scalar>(tolerance) &&
           test_sparse_fisher_scoring<Scalar>(tolerance) &&
           test_singular_average_information<Scalar>(tolerance);
}

} // namespace

int main() {
    bool passed = true;
    if (!run_all<float>(2e-4)) {
        std::cerr << "float REML update checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<double>(1e-11)) {
        std::cerr << "double REML update checks failed" << std::endl;
        passed = false;
    }
    if (!test_sparse_expectation_reduction()) {
        std::cerr << "double REML EM reduction check failed" << std::endl;
        passed = false;
    }
    if (!test_sparse_average_information_product_contraction()) {
        std::cerr << "double REML AI product contraction check failed" << std::endl;
        passed = false;
    }
    if (!test_sparse_average_information_reduction()) {
        std::cerr << "double REML AI reduction check failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
