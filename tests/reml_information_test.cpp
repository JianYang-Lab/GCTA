#include "analysis/reml/REMLInformation.h"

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

template <typename Scalar>
using Matrix = reml_information::Matrix<Scalar>;

template <typename Scalar>
using Vector = reml_information::Vector<Scalar>;

template <typename Scalar>
using Sparse = reml_information::Sparse<Scalar>;

template <typename Scalar>
using Components = reml_information::Components<Scalar>;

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
bool check_values(const Vector<Scalar>& actual, const std::vector<double>& expected,
                  double tolerance, const char* label) {
    if (!check(actual.size() == static_cast<int>(expected.size()),
               "vector dimensions differ")) return false;
    const int num_values = static_cast<int>(actual.size());
    for (int i = 0; i < num_values; i++) {
        if (!check_close(static_cast<double>(actual[i]), expected[static_cast<size_t>(i)],
                         tolerance, label)) {
            std::cerr << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

bool check_different(double left, double right, double margin, const char* message) {
    if (std::abs(left - right) > margin) return true;
    std::cerr << message << ": " << left << " is too close to " << right << std::endl;
    return false;
}

// Four symmetric, non-diagonal relatedness matrices. Index 1 is a decoy that is
// excluded from the reduced models below.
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

// Non-symmetric projection so that trace(PA) cannot be reproduced by an
// accidentally transposed product or by a plain elementwise contraction of the
// Fisher products.
template <typename Scalar>
Matrix<Scalar> make_projection() {
    return make_matrix<Scalar>({{0.9, 0.3, -0.2, 0.1},
                                {0.0, 0.7, 0.4, -0.1},
                                {0.2, -0.3, 0.8, 0.5},
                                {-0.4, 0.1, 0.0, 0.6}});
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

// Independent oracle: form P * A explicitly and take its trace.
template <typename Scalar>
double trace_product(const Matrix<Scalar>& projection, const Matrix<Scalar>& component) {
    return static_cast<double>((projection * component).trace());
}

template <typename Scalar>
double trace_product(const Matrix<Scalar>& projection, const Sparse<Scalar>& component) {
    const Matrix<Scalar> product = projection * component;
    return static_cast<double>(product.trace());
}

template <typename Scalar>
bool test_dense_trace(double tolerance) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    const Matrix<Scalar> projection = make_projection<Scalar>();
    const Matrix<Scalar> non_symmetric = projection - projection.transpose();
    if (!check(non_symmetric.norm() > static_cast<Scalar>(0.5),
               "trace fixture projection is not non-symmetric")) return false;

    const std::vector<int> reduced{0, 2};
    Vector<Scalar> traces;
    reml_information::trace_products(projection, components, reduced, traces);
    const std::vector<double> expected{
        trace_product(projection, components[0]),
        trace_product(projection, components[2])};
    if (!check_values(traces, expected, tolerance, "dense two-component trace differs")) {
        return false;
    }

    // A decoy at component 1 would change both traces substantially.
    const double decoy = trace_product(projection, components[1]);
    if (!check_different(expected[0], decoy, 1.0,
                         "dense trace fixture cannot distinguish decoy 1") ||
        !check_different(expected[1], decoy, 1.0,
                         "dense trace fixture cannot distinguish decoy 1")) return false;

    const std::vector<int> ordered{2, 0, 3};
    reml_information::trace_products(projection, components, ordered, traces);
    const std::vector<double> ordered_expected{
        trace_product(projection, components[2]),
        trace_product(projection, components[0]),
        trace_product(projection, components[3])};
    if (!check_values(traces, ordered_expected, tolerance,
                      "dense ordered trace differs")) return false;
    if (!check_different(ordered_expected[0], ordered_expected[1], 0.5,
                         "dense trace fixture cannot distinguish component order")) {
        return false;
    }
    return true;
}

template <typename Scalar>
bool test_sparse_trace(double tolerance) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    const Components<Scalar> sparse_components =
        make_sparse_components(components);
    const Matrix<Scalar> projection = make_projection<Scalar>();

    const std::vector<int> reduced{0, 2};
    Vector<Scalar> traces;
    reml_information::trace_products(projection, sparse_components, reduced, traces);
    const std::vector<double> expected{
        trace_product(projection, sparse_components[0]),
        trace_product(projection, sparse_components[2])};
    if (!check_values(traces, expected, tolerance, "sparse two-component trace differs")) {
        return false;
    }
    // A decoy at component 1 would change both traces substantially.
    const double decoy = trace_product(projection, sparse_components[1]);
    if (!check_different(expected[0], decoy, 1.0,
                         "sparse trace fixture cannot distinguish decoy 1") ||
        !check_different(expected[1], decoy, 1.0,
                         "sparse trace fixture cannot distinguish decoy 1")) return false;

    const std::vector<int> ordered{2, 0, 3};
    reml_information::trace_products(projection, sparse_components, ordered, traces);
    const std::vector<double> ordered_expected{
        trace_product(projection, sparse_components[2]),
        trace_product(projection, sparse_components[0]),
        trace_product(projection, sparse_components[3])};
    if (!check_values(traces, ordered_expected, tolerance,
                      "sparse ordered trace differs")) return false;

    Vector<Scalar> dense_traces;
    reml_information::trace_products(projection, components, ordered, dense_traces);
    const int num_traces = static_cast<int>(dense_traces.size());
    for (int i = 0; i < num_traces; i++) {
        if (!check_close(static_cast<double>(dense_traces[i]),
                         static_cast<double>(traces[i]), tolerance,
                         "sparse and dense traces differ")) return false;
    }
    return true;
}

template <typename Scalar>
std::vector<Matrix<Scalar>> form_products(const Matrix<Scalar>& projection,
                                          const std::vector<int>& component_indices,
                                          const std::vector<Matrix<Scalar>>& components) {
    std::vector<Matrix<Scalar>> products;
    products.reserve(component_indices.size());
    for (int index : component_indices) products.push_back(projection * components[index]);
    return products;
}

// The sparse trace reduces one value per component column. Its sum must not
// depend on the build's vector packet width: the pinned reference sums with
// SSE2's two-lane grouping, so an AVX2 four-lane reduction changes the trace
// by a few ULP. These diagonal values make that grouping visible; the expected
// value is the baseline build's exact output.
bool test_sparse_trace_reduction() {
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

    Vector<double> traces;
    reml_information::trace_products(projection, components, {0}, traces);
    const double expected = 0x1.9eec13f674656p+14;
    return check(traces.size() == 1 && traces[0] == expected,
                 "sparse trace sum does not use the baseline two-lane reduction");
}

template <typename Scalar>
bool test_dense_fisher(double tolerance) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    const Matrix<Scalar> projection = make_projection<Scalar>();
    const std::vector<int> ordered{2, 0, 3};
    const std::vector<Matrix<Scalar>> products =
        form_products(projection, ordered, components);

    Matrix<Scalar> information;
    reml_information::fisher_information(projection, components, ordered, information);
    if (!check(information.rows() == 3 && information.cols() == 3,
               "dense Fisher dimensions differ")) return false;

    for (int i = 0; i < 3; i++) {
        for (int j = 0; j <= i; j++) {
            const double expected =
                static_cast<double>((products[i] * products[j]).trace());
            if (!check_close(static_cast<double>(information(i, j)), expected, tolerance,
                             "dense Fisher entry differs")) {
                std::cerr << " at " << i << "," << j << std::endl;
                return false;
            }
            if (!check(information(i, j) == information(j, i),
                       "dense Fisher matrix is not exactly symmetric")) return false;
        }
    }

    // Orientation guard: the legacy contraction uses PA_i(k,l) * PA_j(l,k).
    double same_orientation = 0.0;
    for (int k = 0; k < products[0].rows(); k++) {
        for (int column_index = 0; column_index < products[0].cols(); column_index++) {
            same_orientation += static_cast<double>(products[0](k, column_index) * products[1](k, column_index));
        }
    }
    const double transposed_orientation =
        static_cast<double>((products[0] * products[1]).trace());
    if (!check_different(transposed_orientation, same_orientation, 0.1,
                         "Fisher fixture cannot distinguish product orientation")) {
        return false;
    }

    // Decoy guard: component 1 is not part of the model; its Fisher entry with
    // component 0 must differ from the reported 0,1 entry.
    const Matrix<Scalar> decoy_product = projection * components[1];
    const double decoy_entry =
        static_cast<double>((decoy_product * products[1]).trace());
    if (!check_different(static_cast<double>(information(0, 1)), decoy_entry, 0.1,
                         "Fisher fixture cannot distinguish decoy 1")) return false;
    return true;
}

template <typename Scalar>
bool test_sparse_fisher(double tolerance) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    const Components<Scalar> sparse_components =
        make_sparse_components(components);
    const Matrix<Scalar> projection = make_projection<Scalar>();
    const std::vector<int> ordered{2, 0, 3};
    const std::vector<Matrix<Scalar>> products =
        form_products(projection, ordered, components);

    Matrix<Scalar> information;
    reml_information::fisher_information(projection, sparse_components, ordered, information);
    if (!check(information.rows() == 3 && information.cols() == 3,
               "sparse Fisher dimensions differ")) return false;

    for (int i = 0; i < 3; i++) {
        for (int j = 0; j <= i; j++) {
            const double expected =
                static_cast<double>((products[i] * products[j]).trace());
            if (!check_close(static_cast<double>(information(i, j)), expected, tolerance,
                             "sparse Fisher entry differs")) {
                std::cerr << " at " << i << "," << j << std::endl;
                return false;
            }
            if (!check(information(i, j) == information(j, i),
                       "sparse Fisher matrix is not exactly symmetric")) return false;
        }
    }

    Matrix<Scalar> dense_information;
    reml_information::fisher_information(projection, components, ordered, dense_information);
    return check_matrix(information, dense_information, tolerance,
                        "sparse and dense Fisher differ");
}

// The Fisher row contraction must keep separate multiply and add operations on
// AVX2. These two terms make FMA change the baseline row sum by one ULP.
bool test_sparse_fisher_product_contraction() {
    const Matrix<double> projection = Matrix<double>::Identity(2, 2);
    Sparse<double> component(2, 2);
    component.insert(0, 0) = 0x1.2ac57bcd97987p+1;
    component.insert(0, 1) = 0x1.2ac57bcd97987p+1;
    component.insert(1, 0) = 0x1.1bcbcd817c756p+1;
    component.makeCompressed();
    Components<double> components;
    components.push_back(component);

    Matrix<double> information;
    reml_information::fisher_information(projection, components, {0}, information);
    const double expected = 0x1.f98e5895eb211p+3;
    return check(information.rows() == 1 && information.cols() == 1 && information(0, 0) == expected,
                 "sparse Fisher row contracted the baseline multiply-add");
}

template <typename Scalar>
bool test_integrated_inversion(double tolerance, bool sparse) {
    const std::vector<Matrix<Scalar>> components = make_components<Scalar>();
    const Components<Scalar> sparse_components =
        make_sparse_components(components);
    const Matrix<Scalar> projection = make_projection<Scalar>();
    const std::vector<int> ordered{2, 0, 3};
    const std::vector<Matrix<Scalar>> products =
        form_products(projection, ordered, components);

    Matrix<Scalar> information;
    if (sparse) {
        reml_information::fisher_information(projection, sparse_components, ordered,
                                             information);
    } else {
        reml_information::fisher_information(projection, components, ordered,
                                             information);
    }

    Matrix<Scalar> oracle_information(3, 3);
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            oracle_information(i, j) = static_cast<Scalar>(
                static_cast<double>((products[i] * products[j]).trace()));
        }
    }
    const Matrix<Scalar> expected_inverse = oracle_information.inverse();
    if (!check(reml_information::invert(information, 0),
               "adapter-style Fisher inversion failed")) return false;
    return check_matrix(information, expected_inverse, tolerance,
                        "adapter-style inverse differs");
}

template <typename Scalar>
bool test_invert_methods(double tolerance) {
    const Matrix<Scalar> spd =
        make_matrix<Scalar>({{4.0, 1.0, 0.5}, {1.0, 3.0, 0.25}, {0.5, 0.25, 2.0}});
    const Matrix<Scalar> expected = spd.inverse();
    for (int method : {0, 2}) {
        Matrix<Scalar> matrix = spd;
        if (!check(reml_information::invert(matrix, method),
                   "SPD inversion failed")) return false;
        if (!check_matrix(matrix, expected, tolerance,
                          "SPD inverse differs")) return false;
    }
    return true;
}

template <typename Scalar>
bool test_singular_inversion() {
    const Matrix<Scalar> singular = Matrix<Scalar>::Ones(3, 3);
    for (int method : {0, 2}) {
        Matrix<Scalar> matrix = singular;
        if (!check(!reml_information::invert(matrix, method),
                   "singular matrix was reported invertible")) return false;
    }
    Matrix<Scalar> zero = Matrix<Scalar>::Zero(3, 3);
    return check(!reml_information::invert(zero, 0),
                 "zero matrix was reported invertible");
}

template <typename Scalar>
bool run_all(double tolerance) {
    return test_dense_trace<Scalar>(tolerance) &&
           test_sparse_trace<Scalar>(tolerance) &&
           test_dense_fisher<Scalar>(tolerance) &&
           test_sparse_fisher<Scalar>(tolerance) &&
           test_integrated_inversion<Scalar>(tolerance, false) &&
           test_integrated_inversion<Scalar>(tolerance, true) &&
           test_invert_methods<Scalar>(tolerance) &&
           test_singular_inversion<Scalar>();
}

} // namespace

int main() {
    bool passed = true;
    if (!run_all<float>(2e-4)) {
        std::cerr << "float REML information checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<double>(1e-11)) {
        std::cerr << "double REML information checks failed" << std::endl;
        passed = false;
    }
    if (!test_sparse_trace_reduction()) {
        std::cerr << "double REML trace reduction check failed" << std::endl;
        passed = false;
    }
    if (!test_sparse_fisher_product_contraction()) {
        std::cerr << "double REML Fisher contraction check failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
