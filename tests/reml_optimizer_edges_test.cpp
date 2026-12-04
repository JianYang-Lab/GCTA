#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLInversion.h"
#include "analysis/reml/REMLOptimizer.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <iterator>
#include <ostream>
#include <sstream>
#include <string>
#include <system_error>
#include <type_traits>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

std::string strip_ansi(std::string text) {
    std::string clean;
    for (std::size_t i = 0; i < text.size();) {
        if (text[i] == '\033' && i + 1 < text.size() && text[i + 1] == '[') {
            i += 2;
            while (i < text.size() && text[i] != 'm') i++;
            if (i < text.size()) i++;
            continue;
        }
        clean += text[i++];
    }
    return clean;
}

template <typename Actual, typename Expected>
bool expect_close(const Actual& actual, const Expected& expected, double tolerance,
                  const std::string& label) {
    const Eigen::MatrixXd actual_double = actual.template cast<double>();
    const Eigen::MatrixXd expected_double = expected.template cast<double>();
    if (actual_double.rows() != expected_double.rows() ||
        actual_double.cols() != expected_double.cols()) {
        std::cerr << label << ": shape mismatch" << std::endl;
        return false;
    }
    const double scale = std::max(1.0, expected_double.norm());
    const double difference = (actual_double - expected_double).norm();
    if (difference <= tolerance * scale) return true;
    std::cerr << label << ": norm difference " << difference << " exceeds "
              << tolerance * scale << std::endl;
    return false;
}

template <typename Actual, typename Expected>
bool expect_exact(const Actual& actual, const Expected& expected,
                  const std::string& label) {
    const Eigen::MatrixXd actual_double = actual.template cast<double>();
    const Eigen::MatrixXd expected_double = expected.template cast<double>();
    if (actual_double.rows() != expected_double.rows() ||
        actual_double.cols() != expected_double.cols()) {
        std::cerr << label << ": shape mismatch" << std::endl;
        return false;
    }
    if ((actual_double.array() == expected_double.array()).all()) return true;
    std::cerr << label << ": values differ" << std::endl;
    return false;
}

bool expect_double(double actual, double expected, double tolerance,
                   const std::string& label) {
    const double scale = std::max(1.0, std::fabs(expected));
    if (std::fabs(actual - expected) <= tolerance * scale) return true;
    std::cerr << label << ": actual " << actual << ", expected " << expected
              << std::endl;
    return false;
}

bool expect_contains(const std::string& console, const std::string& text,
                     const std::string& label) {
    if (console.find(text) != std::string::npos) return true;
    std::cerr << label << ": console does not contain [" << text << "]\n"
              << console << std::endl;
    return false;
}

template <typename Scalar>
double tolerance_for() {
    return std::is_same<Scalar, double>::value ? 1e-8 : 1e-4;
}

struct DenseFixture {
    std::vector<Eigen::MatrixXd> components_;
    std::vector<int> indices_;
    std::vector<std::string> names_;
    Eigen::MatrixXd covariates_;
    Eigen::VectorXd phenotype_;
};

// Two mixed identity/correlation components with a one-column design. The
// information matrix is invertible because the components are not multiples of
// one another.
DenseFixture mixed_fixture() {
    DenseFixture fixture;
    fixture.components_.resize(2);
    fixture.components_[0] = (Eigen::MatrixXd(5, 5) << 1.0, 0.2, 0.1, 0.0, 0.0,
                              0.2, 1.1, 0.25, 0.05, 0.0,
                              0.1, 0.25, 0.9, 0.1, 0.05,
                              0.0, 0.05, 0.1, 1.2, 0.15,
                              0.0, 0.0, 0.05, 0.15, 1.05)
                                 .finished();
    fixture.components_[1] = Eigen::MatrixXd::Identity(5, 5);
    fixture.indices_ = {0, 1};
    fixture.names_ = {"V(G)", "V(e)"};
    fixture.covariates_ = Eigen::MatrixXd::Ones(5, 1);
    fixture.phenotype_ = (Eigen::VectorXd(5) << 0.8, -1.1, 0.4, 1.6, -0.3).finished();
    return fixture;
}

// A single identity component whose EM update is an exact fixed point when the
// phenotype is centred and its sum of squares equals n - 1. With a one-column
// design of ones and five samples, the projection trace equals the score.
DenseFixture fixed_point_fixture() {
    DenseFixture fixture;
    fixture.components_.resize(1);
    fixture.components_[0] = Eigen::MatrixXd::Identity(5, 5);
    fixture.indices_ = {0};
    fixture.names_ = {"V(e)"};
    fixture.covariates_ = Eigen::MatrixXd::Ones(5, 1);
    fixture.phenotype_ = (Eigen::VectorXd(5) << 1.0, -1.0, 1.0, -1.0, 0.0).finished();
    return fixture;
}

// Three identity components. The initial variances put two components below
// zero; both EM updates stay negative and the third update stays positive.
DenseFixture constraint_fixture() {
    DenseFixture fixture;
    fixture.components_.assign(3, Eigen::MatrixXd::Identity(4, 4));
    fixture.indices_ = {0, 1, 2};
    fixture.names_ = {"V(G1)", "V(G2)", "V(e)"};
    fixture.covariates_ = Eigen::MatrixXd::Ones(4, 1);
    fixture.phenotype_ = (Eigen::VectorXd(4) << 1.0, -1.0, 0.0, 0.0).finished();
    return fixture;
}

struct BivariateFixture {
    std::vector<Eigen::MatrixXd> components_;
    std::vector<int> indices_;
    std::vector<std::string> names_;
    Eigen::MatrixXd covariates_;
    Eigen::VectorXd phenotype_;
    bivariate_reml::CorrelationLayout layout_;
};

// Two residual identity blocks on the diagonal with no genetic component.
BivariateFixture bivariate_mixed_fixture() {
    BivariateFixture fixture;
    fixture.components_.assign(2, Eigen::MatrixXd::Zero(6, 6));
    fixture.components_[0].topLeftCorner(3, 3) =
        (Eigen::MatrixXd(3, 3) << 1.0, 0.2, 0.1, 0.2, 1.1, 0.25, 0.1, 0.25,
         0.9)
            .finished();
    fixture.components_[1].bottomRightCorner(3, 3) =
        (Eigen::MatrixXd(3, 3) << 1.2, 0.15, 0.05, 0.15, 0.9, 0.2, 0.05, 0.2,
         1.05)
            .finished();
    fixture.indices_ = {0, 1};
    fixture.names_ = {"V(e)_tr1", "V(e)_tr2"};
    fixture.covariates_ = Eigen::MatrixXd::Ones(6, 1);
    fixture.phenotype_ = (Eigen::VectorXd(6) << 0.5, -1.0, 1.3, -0.4, 0.9, 0.2)
                             .finished();
    fixture.layout_ = bivariate_reml::CorrelationLayout{{0}, {1}, {}};
    return fixture;
}

// A six-sample bivariate fixture that is the analogue of fixedPointFixture.
BivariateFixture bivariate_fixed_point_fixture() {
    BivariateFixture fixture;
    fixture.components_.resize(1);
    fixture.components_[0] = Eigen::MatrixXd::Identity(5, 5);
    fixture.indices_ = {0};
    fixture.names_ = {"V(e)"};
    fixture.covariates_ = Eigen::MatrixXd::Ones(5, 1);
    fixture.phenotype_ = (Eigen::VectorXd(5) << 1.0, -1.0, 1.0, -1.0, 0.0).finished();
    return fixture;
}

// Three components where the trait-1 list has two negative variances and the
// trait-2 list is a separate component. The legacy marker uses each list's
// local loop index, so the constraint count is two and exceeds half of the
// three components.
BivariateFixture bivariate_half_constraint_fixture() {
    BivariateFixture fixture;
    fixture.components_.assign(3, Eigen::MatrixXd::Zero(6, 6));
    fixture.components_[0] = Eigen::MatrixXd::Identity(6, 6);
    fixture.components_[1] = Eigen::MatrixXd::Identity(6, 6);
    fixture.components_[2] = 10.0 * Eigen::MatrixXd::Identity(6, 6);
    fixture.indices_ = {0, 1, 2};
    fixture.names_ = {"V(G1)", "V(G2)", "V(e)"};
    fixture.covariates_ = Eigen::MatrixXd::Ones(6, 1);
    fixture.phenotype_ = (Eigen::VectorXd(6) << 1.0, -1.0, 0.0, 1.0, -1.0, 0.0)
                             .finished();
    fixture.layout_ = bivariate_reml::CorrelationLayout{{0, 1}, {2}, {}};
    return fixture;
}

template <typename Scalar>
std::vector<reml_optimizer::Matrix<Scalar>> cast_components(
    const std::vector<Eigen::MatrixXd>& dense) {
    std::vector<reml_optimizer::Matrix<Scalar>> result(dense.size());
    for (std::size_t i = 0; i < dense.size(); i++) {
        result[i] = dense[i].template cast<Scalar>();
    }
    return result;
}

template <typename Scalar>
bivariate_reml::Components<Scalar> sparse_components(
    const std::vector<Eigen::MatrixXd>& dense) {
    bivariate_reml::Components<Scalar> result(dense.size());
    for (std::size_t k = 0; k < dense.size(); k++) {
        bivariate_reml::Sparse<Scalar> sparse(dense[k].rows(), dense[k].cols());
        for (int i = 0; i < dense[k].rows(); i++) {
            for (int j = 0; j < dense[k].cols(); j++) {
                if (dense[k](i, j) != 0.0) {
                    sparse.coeffRef(i, j) = static_cast<Scalar>(dense[k](i, j));
                }
            }
        }
        sparse.makeCompressed();
        result[k] = sparse;
    }
    return result;
}

template <typename Scalar>
reml_optimizer::Vector<Scalar> initial_vector(
    std::initializer_list<double> values) {
    reml_optimizer::Vector<Scalar> result(static_cast<int>(values.size()));
    int index = 0;
    for (double value : values) result[index++] = static_cast<Scalar>(value);
    return result;
}

template <typename Scalar>
struct Outcome {
    reml_optimizer::UnivariateResult result_;
    reml_optimizer::Matrix<Scalar> inverse_v_;
    reml_optimizer::Matrix<Scalar> projection_;
    reml_optimizer::Matrix<Scalar> inverse_vx_;
    reml_optimizer::Matrix<Scalar> inverse_xt_vx_;
    reml_optimizer::Matrix<Scalar> information_;
    reml_optimizer::Vector<Scalar> py_;
    reml_optimizer::Vector<Scalar> variance_;
    std::string console_;
};

template <typename Scalar>
Outcome<Scalar> run_dense(const DenseFixture& fixture,
                          const std::vector<double>& initial, bool prior_variance,
                          bool no_constraint,
                          const reml_optimizer::UnivariateOptions& options,
                          bool within_family, bool capture_output = true) {
    const std::vector<reml_optimizer::Matrix<Scalar>> components =
        cast_components<Scalar>(fixture.components_);
    const reml_optimizer::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_optimizer::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    reml_optimizer::Vector<Scalar> variance(static_cast<int>(initial.size()));
    const int num_components = static_cast<int>(variance.size());
    for (int i = 0; i < num_components; i++) {
        variance[i] = static_cast<Scalar>(initial[i]);
    }

    Outcome<Scalar> outcome;
    std::ostringstream captured;
    std::streambuf* saved = nullptr;
    if (capture_output) saved = std::cout.rdbuf(captured.rdbuf());
    if (within_family) {
        const bivariate_reml::Components<Scalar> sparse =
            sparse_components<Scalar>(fixture.components_);
        const reml_optimizer::WithinFamilyInput<Scalar> input{
            sparse, fixture.indices_, covariates, phenotype, fixture.names_, 1.0,
            prior_variance, no_constraint};
        outcome.result_ = reml_optimizer::run_within_family(
            input, options, outcome.inverse_v_, outcome.projection_, outcome.inverse_vx_,
            outcome.inverse_xt_vx_, outcome.information_, outcome.py_, variance);
    } else {
        const reml_optimizer::UnivariateInput<Scalar> input{
            components, fixture.indices_, covariates, phenotype, fixture.names_, 1.0,
            prior_variance, no_constraint};
        outcome.result_ = reml_optimizer::run_univariate(
            input, options, outcome.inverse_v_, outcome.projection_, outcome.inverse_vx_,
            outcome.inverse_xt_vx_, outcome.information_, outcome.py_, variance);
    }
    outcome.variance_ = variance;
    if (capture_output) {
        std::cout.rdbuf(saved);
        outcome.console_ = strip_ansi(captured.str());
    }
    return outcome;
}

template <typename Scalar>
Outcome<Scalar> run_sparse(const BivariateFixture& fixture,
                           const std::vector<double>& initial, bool prior_variance,
                           bool no_constraint, bool no_correlation_constraint,
                           const reml_optimizer::UnivariateOptions& options,
                           bool capture_output = true) {
    bivariate_reml::Components<Scalar> components =
        sparse_components<Scalar>(fixture.components_);
    const reml_optimizer::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_optimizer::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    reml_optimizer::Vector<Scalar> variance(static_cast<int>(initial.size()));
    const int num_components = static_cast<int>(variance.size());
    for (int i = 0; i < num_components; i++) {
        variance[i] = static_cast<Scalar>(initial[i]);
    }
    bivariate_reml::CorrelationLayout layout = fixture.layout_;
    bivariate_reml::CorrelationLayout original_layout = fixture.layout_;
    const std::vector<double> fixed_values;
    const bivariate_reml::Components<Scalar> original_components = components;
    int v_inverse_method = 0;
    const reml_optimizer::BivariateInput<Scalar> input{
        components, fixture.indices_, layout, covariates, phenotype, fixture.names_,
        1.0, prior_variance, no_constraint, false, no_correlation_constraint, false,
        original_layout, fixed_values, original_components, v_inverse_method};

    Outcome<Scalar> outcome;
    std::ostringstream captured;
    std::streambuf* saved = nullptr;
    if (capture_output) saved = std::cout.rdbuf(captured.rdbuf());
    outcome.result_ = reml_optimizer::run_bivariate(
        input, options, outcome.inverse_v_, outcome.projection_, outcome.inverse_vx_,
        outcome.inverse_xt_vx_, outcome.information_, outcome.py_, variance);
    outcome.variance_ = variance;
    if (capture_output) {
        std::cout.rdbuf(saved);
        outcome.console_ = strip_ansi(captured.str());
    }
    return outcome;
}

// Independent dense restatement of the driver state at one variance vector.
struct OracleState {
    Eigen::MatrixXd projection_;
    Eigen::VectorXd py_;
    Eigen::VectorXd traces_;
    Eigen::VectorXd scores_;
    Eigen::MatrixXd information_;
    double log_likelihood_ = 0.0;
};

OracleState oracle_at(const std::vector<Eigen::MatrixXd>& components,
                      const std::vector<int>& indices,
                      const Eigen::MatrixXd& covariates,
                      const Eigen::VectorXd& phenotype,
                      const Eigen::VectorXd& variance) {
    const auto sample_count = static_cast<int>(phenotype.size());
    Eigen::MatrixXd covariance =
        Eigen::MatrixXd::Zero(sample_count, sample_count);
    for (std::size_t i = 0; i < indices.size(); i++) {
        covariance += variance[i] * components[indices[i]];
    }
    const Eigen::MatrixXd inverse = covariance.inverse();
    const Eigen::MatrixXd inverse_vx = inverse * covariates;
    const Eigen::MatrixXd xtvx = covariates.transpose() * inverse_vx;
    const double logdet_x = std::log(xtvx.determinant());
    const double logdet_v = covariance.ldlt().vectorD().array().log().sum();

    OracleState oracle;
    oracle.projection_ = inverse - inverse_vx * xtvx.inverse() * inverse_vx.transpose();
    oracle.py_ = oracle.projection_ * phenotype;
    oracle.log_likelihood_ =
        -0.5 * (logdet_x + logdet_v + (phenotype.transpose() * oracle.py_)(0, 0));
    oracle.traces_.resize(static_cast<int>(indices.size()));
    oracle.scores_.resize(static_cast<int>(indices.size()));
    oracle.information_.resize(static_cast<int>(indices.size()),
                               static_cast<int>(indices.size()));
    for (std::size_t i = 0; i < indices.size(); i++) {
        const Eigen::MatrixXd& component = components[indices[i]];
        oracle.traces_(i) = (oracle.projection_ * component).trace();
        oracle.scores_(i) = (oracle.py_.transpose() * component * oracle.py_)(0, 0);
    }
    const int num_indices = static_cast<int>(indices.size());
    for (int i = 0; i < num_indices; i++) {
        for (int j = 0; j <= i; j++) {
            const double value =
                (oracle.projection_ * components[indices[i]] * oracle.projection_ *
                 components[indices[j]])
                    .trace();
            oracle.information_(i, j) = oracle.information_(j, i) = value;
        }
    }
    return oracle;
}

OracleState oracle_of(const DenseFixture& fixture,
                      const std::vector<double>& variance) {
    Eigen::VectorXd vector(static_cast<int>(variance.size()));
    const int num_values = static_cast<int>(vector.size());
    for (int i = 0; i < num_values; i++) vector[i] = variance[i];
    return oracle_at(fixture.components_, fixture.indices_, fixture.covariates_,
                     fixture.phenotype_, vector);
}

OracleState oracle_of(const BivariateFixture& fixture,
                      const std::vector<double>& variance) {
    Eigen::VectorXd vector(static_cast<int>(variance.size()));
    const int num_values = static_cast<int>(vector.size());
    for (int i = 0; i < num_values; i++) vector[i] = variance[i];
    return oracle_at(fixture.components_, fixture.indices_, fixture.covariates_,
                     fixture.phenotype_, vector);
}

Eigen::VectorXd fisher_step(const OracleState& oracle) {
    return oracle.information_.inverse() * oracle.scores_;
}

// The iteration line is "iter\tlogL\tv0\tv1...\t". The printed values are the
// variances produced in that iteration, while the printed log likelihood is
// the one evaluated at the previous variance.
struct PrintedIteration {
    bool found_ = false;
    double log_likelihood_ = 0.0;
    std::vector<double> variance_;
};

PrintedIteration printed_iteration(const std::string& console, int iteration) {
    PrintedIteration printed;
    const std::string prefix = std::to_string(iteration) + "\t";
    std::size_t start = 0;
    while (start < console.size()) {
        std::size_t end = console.find('\n', start);
        if (end == std::string::npos) end = console.size();
        const std::string line = console.substr(start, end - start);
        if (line.rfind(prefix, 0) == 0) {
            std::vector<std::string> fields;
            std::stringstream stream(line);
            std::string field;
            while (std::getline(stream, field, '\t')) fields.push_back(field);
            if (fields.size() >= 3) {
                printed.found_ = true;
                printed.log_likelihood_ = std::stod(fields[1]);
                for (std::size_t i = 2; i < fields.size(); i++) {
                    if (fields[i].empty()) continue;
                    printed.variance_.push_back(std::stod(fields[i]));
                }
            }
        }
        start = end + 1;
    }
    return printed;
}

bool expect_printed_iteration(const std::string& console, int iteration,
                              const OracleState& oracle,
                              const Eigen::VectorXd& expected_variance,
                              double tolerance, const std::string& label) {
    const PrintedIteration printed = printed_iteration(console, iteration);
    if (!check(printed.found_, label + ": iteration line not found")) return false;
    if (!expect_double(printed.log_likelihood_, oracle.log_likelihood_, 2e-2,
                       label + " printed log likelihood")) {
        return false;
    }
    if (printed.variance_.size() != static_cast<std::size_t>(expected_variance.size())) {
        std::cerr << label << ": unexpected component count on the iteration line"
                  << std::endl;
        return false;
    }
    const int num_expected_variances =
        static_cast<int>(expected_variance.size());
    for (int i = 0; i < num_expected_variances; i++) {
        if (!expect_double(printed.variance_[static_cast<std::size_t>(i)],
                           expected_variance[i], tolerance,
                           label + " printed variance")) {
            return false;
        }
    }
    return true;
}

// Independent restatement of the legacy univariate variance constraint.
Eigen::VectorXd constrain_univariate_oracle(Eigen::VectorXd values,
                                            double phenotypic_variance) {
    const double floor_value = phenotypic_variance * 1e-6;
    double delta = 0.0;
    int count = 0;
    std::vector<int> constrained(values.size(), 0);
    const int num_values = static_cast<int>(values.size());
    for (int i = 0; i < num_values; i++) {
        if (values[i] < 0.0) {
            delta += floor_value - values[i];
            values[i] = floor_value;
            constrained[i] = 1;
            count++;
        }
    }
    delta /= (values.size() - count);
    for (int i = 0; i < num_values; i++) {
        if (constrained[i] < 1 && values[i] > delta) values[i] -= delta;
    }
    return values;
}

// Independent restatement of the legacy bivariate variance constraint. The
// marker uses each trait's local loop index and delta is never reset.
Eigen::VectorXd constrain_bivariate_oracle(Eigen::VectorXd values,
                                           const std::vector<int>& trait1,
                                           const std::vector<int>& trait2,
                                           double phenotypic_variance) {
    const double floor_value = phenotypic_variance * 1e-6;
    double delta = 0.0;
    int count = 0;
    std::vector<int> constrained(values.size(), 0);
    for (std::size_t i = 0; i < trait1.size(); i++) {
        const int position = trait1[i];
        if (values[position] < 0.0) {
            delta += floor_value - values[position];
            values[position] = floor_value;
            constrained[i] = 1;
            count++;
        }
    }
    delta /= (trait1.size() - count);
    for (std::size_t i = 0; i < trait1.size(); i++) {
        const int position = trait1[i];
        if (constrained[position] < 1 && values[position] > delta) {
            values[position] -= delta;
        }
    }

    count = 0;
    for (std::size_t i = 0; i < trait2.size(); i++) {
        const int position = trait2[i];
        if (values[position] < 0.0) {
            delta += floor_value - values[position];
            values[position] = floor_value;
            constrained[i] = 1;
            count++;
        }
    }
    delta /= (trait2.size() - count);
    for (std::size_t i = 0; i < trait2.size(); i++) {
        const int position = trait2[i];
        if (constrained[position] < 1 && values[position] > delta) {
            values[position] -= delta;
        }
    }
    return values;
}

reml_optimizer::UnivariateOptions base_options(int method, int max_iterations) {
    reml_optimizer::UnivariateOptions options;
    options.method_ = method;
    options.max_iterations_ = max_iterations;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};
    return options;
}

template <typename Scalar>
bool test_fisher_scoring(const DenseFixture& fixture,
                         const std::vector<double>& initial, bool within_family,
                         const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(1, 1);
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome =
        run_dense<Scalar>(fixture, initial, true, true, options, within_family);
    const double tolerance = tolerance_for<Scalar>();
    const OracleState oracle = oracle_of(fixture, initial);
    const Eigen::VectorXd expected = fisher_step(oracle);

    if (!expect_contains(outcome.console_, "Prior values of variance components:",
                         label)) {
        return false;
    }
    if (!expect_contains(outcome.console_, "logL: ", label)) return false;
    if (!check(outcome.result_.method_ == 1, label + ": method changed")) return false;
    if (!check(!outcome.result_.information_not_invertible_,
               label + ": information flagged as singular")) {
        return false;
    }
    if (!expect_close(outcome.variance_, expected, tolerance, label + " update")) {
        return false;
    }
    if (!expect_close(outcome.information_, 2.0 * oracle.information_.inverse(),
                      tolerance, label + " information")) {
        return false;
    }
    return expect_double(outcome.result_.log_likelihood_, oracle.log_likelihood_,
                         tolerance, label + " log likelihood");
}

template <typename Scalar>
bool test_fisher_scoring_bivariate(const BivariateFixture& fixture,
                                   const std::vector<double>& initial,
                                   const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(1, 1);
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome = run_sparse<Scalar>(
        fixture, initial, true, true, true, options);
    const double tolerance = tolerance_for<Scalar>();
    const OracleState oracle = oracle_of(fixture, initial);
    const Eigen::VectorXd expected = fisher_step(oracle);

    if (!expect_contains(outcome.console_, "logL: ", label)) return false;
    if (!check(outcome.result_.method_ == 1, label + ": method changed")) return false;
    if (!check(!outcome.result_.information_not_invertible_,
               label + ": information flagged as singular")) {
        return false;
    }
    if (!expect_close(outcome.variance_, expected, tolerance, label + " update")) {
        return false;
    }
    return expect_close(outcome.information_, 2.0 * oracle.information_.inverse(),
                        tolerance, label + " information");
}

template <typename Scalar>
bool test_em_warm_up(const DenseFixture& fixture, const std::vector<double>& initial,
                     bool within_family, const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(0, 1);
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome =
        run_dense<Scalar>(fixture, initial, false, true, options, within_family);
    const double tolerance = tolerance_for<Scalar>();
    const OracleState oracle = oracle_of(fixture, initial);
    Eigen::VectorXd expected(static_cast<int>(initial.size()));
    const int num_components = static_cast<int>(expected.size());
    for (int i = 0; i < num_components; i++) {
        expected[i] = initial[static_cast<std::size_t>(i)] -
                      initial[static_cast<std::size_t>(i)] *
                          initial[static_cast<std::size_t>(i)] *
                          (oracle.traces_[i] - oracle.scores_[i]) /
                          fixture.phenotype_.size();
    }

    if (!expect_contains(outcome.console_,
                         "Calculating prior values of variance components by EM-REML",
                         label)) {
        return false;
    }
    if (!expect_contains(outcome.console_, "Updated prior values: ", label)) {
        return false;
    }
    if (!check(outcome.result_.method_ == 2, label + ": warm-up did not use EM")) {
        return false;
    }
    return expect_close(outcome.variance_, expected, tolerance, label + " EM update");
}

template <typename Scalar>
bool test_em_warm_up_bivariate(const BivariateFixture& fixture,
                               const std::vector<double>& initial,
                               const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(0, 1);
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome = run_sparse<Scalar>(
        fixture, initial, false, true, true, options);
    const double tolerance = tolerance_for<Scalar>();
    const OracleState oracle = oracle_of(fixture, initial);
    Eigen::VectorXd expected(static_cast<int>(initial.size()));
    const int num_components = static_cast<int>(expected.size());
    for (int i = 0; i < num_components; i++) {
        expected[i] = initial[static_cast<std::size_t>(i)] -
                      initial[static_cast<std::size_t>(i)] *
                          initial[static_cast<std::size_t>(i)] *
                          (oracle.traces_[i] - oracle.scores_[i]) /
                          fixture.phenotype_.size();
    }
    if (!expect_contains(outcome.console_, "Updated prior values: ", label)) {
        return false;
    }
    if (!check(outcome.result_.method_ == 2, label + ": warm-up did not use EM")) {
        return false;
    }
    return expect_close(outcome.variance_, expected, tolerance, label + " EM update");
}

template <typename Scalar>
bool test_converged_em(const DenseFixture& fixture, bool within_family,
                       const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(2, 2);
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome =
        run_dense<Scalar>(fixture, {1.0}, true, true, options, within_family);
    const double tolerance = tolerance_for<Scalar>();
    const OracleState oracle = oracle_of(fixture, {1.0});

    if (!expect_contains(outcome.console_, "Log-likelihood ratio converged.",
                         label)) {
        return false;
    }
    if (!check(outcome.result_.method_ == 2, label + ": method changed")) return false;
    if (!expect_close(outcome.variance_, initial_vector<Scalar>({1.0}), tolerance,
                      label + " fixed point")) {
        return false;
    }
    return expect_close(outcome.information_, 2.0 * oracle.information_.inverse(),
                        tolerance, label + " final information");
}

template <typename Scalar>
bool test_converged_em_bivariate(const BivariateFixture& fixture,
                                 const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(2, 2);
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome = run_sparse<Scalar>(
        fixture, {1.0}, true, true, true, options);
    const double tolerance = tolerance_for<Scalar>();
    const OracleState oracle = oracle_of(fixture, {1.0});

    if (!expect_contains(outcome.console_, "Log-likelihood ratio converged.",
                         label)) {
        return false;
    }
    if (!check(outcome.result_.method_ == 2, label + ": method changed")) return false;
    if (!expect_close(outcome.variance_, initial_vector<Scalar>({1.0}), tolerance,
                      label + " fixed point")) {
        return false;
    }
    return expect_close(outcome.information_, 2.0 * oracle.information_.inverse(),
                        tolerance, label + " final information");
}

// Fisher scoring moves the single variance straight to q0 / (n - 1); the
// second iteration prints that fixed point while the likelihood change keeps
// the run from declaring convergence.
template <typename Scalar>
bool test_second_iteration(const DenseFixture& fixture, bool within_family,
                           const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(1, 2);
    options.force_converge_ = true;
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome =
        run_dense<Scalar>(fixture, {3.0}, true, true, options, within_family);
    const double tolerance = tolerance_for<Scalar>();
    const OracleState second = oracle_of(fixture, {1.0});
    const Eigen::VectorXd second_update = fisher_step(second);

    if (!expect_contains(outcome.console_, "Running Fisher-scoring REML algorithm",
                         label)) {
        return false;
    }
    if (!expect_contains(outcome.console_, "Iter.\tlogL\tV(e)\t", label)) {
        return false;
    }
    if (!expect_printed_iteration(outcome.console_, 1, second, second_update, 1e-4,
                                  label)) {
        return false;
    }
    if (!expect_close(outcome.variance_, second_update, tolerance,
                      label + " second variance")) {
        return false;
    }
    return expect_double(outcome.result_.log_likelihood_, second.log_likelihood_,
                         tolerance, label + " second log likelihood");
}

template <typename Scalar>
bool test_second_iteration_bivariate(const BivariateFixture& fixture,
                                     const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(1, 2);
    options.force_converge_ = true;
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome = run_sparse<Scalar>(
        fixture, {3.0}, true, true, true, options);
    const double tolerance = tolerance_for<Scalar>();
    const OracleState second = oracle_of(fixture, {1.0});
    const Eigen::VectorXd second_update = fisher_step(second);

    if (!expect_contains(outcome.console_, "Running Fisher-scoring REML algorithm",
                         label)) {
        return false;
    }
    if (!expect_printed_iteration(outcome.console_, 1, second, second_update, 1e-4,
                                  label)) {
        return false;
    }
    if (!expect_close(outcome.variance_, second_update, tolerance,
                      label + " second variance")) {
        return false;
    }
    return expect_double(outcome.result_.log_likelihood_, second.log_likelihood_,
                         tolerance, label + " second log likelihood");
}

template <typename Scalar>
bool test_not_converged_warning(const DenseFixture& fixture, bool within_family,
                                const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(0, 1);
    options.force_converge_ = true;
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome =
        run_dense<Scalar>(fixture, {0.7, 0.3}, true, true, options, within_family);
    if (!expect_contains(outcome.console_,
                         "Warning: Log-likelihood not converged. Results are not reliable.",
                         label)) {
        return false;
    }
    return check(outcome.result_.method_ == 0, label + ": method changed");
}

template <typename Scalar>
bool test_not_converged_warning_bivariate(const BivariateFixture& fixture,
                                          const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(0, 1);
    options.force_converge_ = true;
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome =
        run_sparse<Scalar>(fixture, {0.7, 0.3}, true, true, true, options);
    if (!expect_contains(outcome.console_,
                         "Warning: Log-likelihood not converged. Results are not reliable.",
                         label)) {
        return false;
    }
    return check(outcome.result_.method_ == 0, label + ": method changed");
}

template <typename Scalar>
bool test_fixed_variance(const DenseFixture& fixture, bool within_family,
                         const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(0, 5);
    options.fixed_variance_ = true;
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome =
        run_dense<Scalar>(fixture, {0.7, 0.3}, true, true, options, within_family);
    if (!expect_contains(outcome.console_, "Variance components are fixed at: ",
                         label)) {
        return false;
    }
    if (!expect_contains(outcome.console_,
                         "Warning: the model is evaluated at fixed variance components.",
                         label)) {
        return false;
    }
    if (!expect_exact(outcome.variance_, initial_vector<Scalar>({0.7, 0.3}),
                      label + " fixed variance")) {
        return false;
    }
    return check(outcome.result_.method_ == 0, label + ": method changed");
}

template <typename Scalar>
bool test_fixed_variance_bivariate(const BivariateFixture& fixture,
                                   const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(0, 5);
    options.fixed_variance_ = true;
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome =
        run_sparse<Scalar>(fixture, {0.7, 0.3}, true, true, true, options);
    if (!expect_contains(outcome.console_, "Variance components are fixed at: ",
                         label)) {
        return false;
    }
    if (!expect_exact(outcome.variance_, initial_vector<Scalar>({0.7, 0.3}),
                      label + " fixed variance")) {
        return false;
    }
    return expect_contains(outcome.console_,
                           "Warning: the model is evaluated at fixed variance components.",
                           label);
}

template <typename Scalar>
bool test_constrained_warning(const DenseFixture& fixture, bool within_family,
                              const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(2, 1);
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome = run_dense<Scalar>(
        fixture, {-0.1, -0.1, 3.0}, true, false, options, within_family);
    const double tolerance = tolerance_for<Scalar>();
    const OracleState oracle = oracle_of(fixture, {-0.1, -0.1, 3.0});
    const std::vector<double> initial{-0.1, -0.1, 3.0};
    Eigen::VectorXd expected(3);
    for (int i = 0; i < 3; i++) {
        expected[i] = initial[static_cast<std::size_t>(i)] -
                      initial[static_cast<std::size_t>(i)] *
                          initial[static_cast<std::size_t>(i)] *
                          (oracle.traces_[i] - oracle.scores_[i]) /
                          fixture.phenotype_.size();
    }
    expected = constrain_univariate_oracle(expected, 1.0);

    if (!expect_contains(outcome.console_,
                         "Warning: more than half of the variance components are constrained.",
                         label)) {
        return false;
    }
    return expect_close(outcome.variance_, expected, tolerance,
                        label + " constrained EM update");
}

template <typename Scalar>
bool test_constrained_warning_bivariate(const BivariateFixture& fixture,
                                        const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(2, 1);
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome = run_sparse<Scalar>(
        fixture, {-0.1, -0.1, 0.3}, true, false, true, options);
    const double tolerance = tolerance_for<Scalar>();
    const OracleState oracle = oracle_of(fixture, {-0.1, -0.1, 0.3});
    const std::vector<double> initial{-0.1, -0.1, 0.3};
    Eigen::VectorXd expected(3);
    for (int i = 0; i < 3; i++) {
        expected[i] = initial[static_cast<std::size_t>(i)] -
                      initial[static_cast<std::size_t>(i)] *
                          initial[static_cast<std::size_t>(i)] *
                          (oracle.traces_[i] - oracle.scores_[i]) /
                          fixture.phenotype_.size();
    }
    expected = constrain_bivariate_oracle(expected, fixture.layout_.trait1_,
                                          fixture.layout_.trait2_, 1.0);

    if (!expect_contains(outcome.console_,
                         "Warning: more than half of the variance components are constrained.",
                         label)) {
        return false;
    }
    return expect_close(outcome.variance_, expected, tolerance,
                        label + " constrained EM update");
}

template <typename Scalar>
bool test_force_information_failure(const DenseFixture& fixture, bool within_family,
                                    int method, const std::string& label) {
    DenseFixture singular = fixture;
    const std::size_t zero_position = within_family ? 0 : 1;
    singular.components_[zero_position] = Eigen::MatrixXd::Zero(
        singular.components_[zero_position].rows(),
        singular.components_[zero_position].cols());
    reml_optimizer::UnivariateOptions options = base_options(method, 1);
    options.force_converge_ = true;
    options.allow_constrained_run_ = true;
    const std::vector<double> initial{0.7, 0.3};
    const Outcome<Scalar> outcome =
        run_dense<Scalar>(singular, initial, true, true, options, within_family);

    if (!expect_contains(outcome.console_,
                         "Warning: the information matrix is not invertible.",
                         label)) {
        return false;
    }
    if (!check(outcome.result_.information_not_invertible_,
               label + ": information failure was not flagged")) {
        return false;
    }
    return expect_exact(outcome.variance_, initial_vector<Scalar>({0.7, 0.3}),
                        label + " failed update changed the variance");
}

template <typename Scalar>
bool test_force_information_failure_bivariate(const BivariateFixture& fixture,
                                              int method, const std::string& label) {
    BivariateFixture singular = fixture;
    singular.components_.assign(2, Eigen::MatrixXd::Zero(
                                       singular.phenotype_.size(),
                                       singular.phenotype_.size()));
    singular.components_[0] = Eigen::MatrixXd::Identity(
        singular.phenotype_.size(), singular.phenotype_.size());
    singular.indices_ = {0, 1};
    singular.names_ = {"V(G)", "V(e)"};
    singular.layout_ = bivariate_reml::CorrelationLayout{{}, {}, {}};
    reml_optimizer::UnivariateOptions options = base_options(method, 1);
    options.force_converge_ = true;
    options.allow_constrained_run_ = true;
    const std::vector<double> initial{0.7, 0.3};
    const Outcome<Scalar> outcome =
        run_sparse<Scalar>(singular, initial, true, true, true, options);

    if (!expect_contains(outcome.console_,
                         "Warning: the information matrix is not invertible.",
                         label)) {
        return false;
    }
    if (!check(outcome.result_.information_not_invertible_,
               label + ": information failure was not flagged")) {
        return false;
    }
    return expect_exact(outcome.variance_, initial_vector<Scalar>({0.7, 0.3}),
                        label + " failed update changed the variance");
}

template <typename Scalar>
bool test_information_preset(const DenseFixture& fixture, bool within_family,
                             const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(1, 2);
    options.force_converge_ = true;
    options.information_not_invertible_ = true;
    options.allow_constrained_run_ = true;
    const Outcome<Scalar> outcome =
        run_dense<Scalar>(fixture, {0.7, 0.3}, true, true, options, within_family);
    if (!check(outcome.result_.information_not_invertible_,
               label + ": preset flag was cleared")) {
        return false;
    }
    return expect_exact(outcome.variance_, initial_vector<Scalar>({0.7, 0.3}),
                        label + " preset flag still applied the Fisher step");
}

// Three diagonal components with orthogonal ranges and a block-constant
// design. The third block of the phenotype is constant, so Fisher scoring
// sends the third variance to exactly zero; V loses that block and the next
// inversion fails, exercising the rollback to the previous variance.
DenseFixture singular_variance_fixture() {
    DenseFixture fixture;
    fixture.components_.assign(3, Eigen::MatrixXd::Zero(6, 6));
    fixture.components_[0].topLeftCorner(2, 2) = Eigen::MatrixXd::Identity(2, 2);
    fixture.components_[1].block(2, 2, 2, 2) = Eigen::MatrixXd::Identity(2, 2);
    fixture.components_[2].bottomRightCorner(2, 2) = Eigen::MatrixXd::Identity(2, 2);
    fixture.indices_ = {0, 1, 2};
    fixture.names_ = {"V(G1)", "V(G2)", "V(e)"};
    fixture.covariates_ = Eigen::MatrixXd::Zero(6, 3);
    fixture.covariates_(0, 0) = 1.0;
    fixture.covariates_(1, 0) = 1.0;
    fixture.covariates_(2, 1) = 1.0;
    fixture.covariates_(3, 1) = 1.0;
    fixture.covariates_(4, 2) = 1.0;
    fixture.covariates_(5, 2) = 1.0;
    fixture.phenotype_ =
        (Eigen::VectorXd(6) << 1.0, -1.0, 0.5, -0.5, 2.0, 2.0).finished();
    return fixture;
}

#ifndef _WIN32
struct DeathResult {
    int status_ = 0;
    std::string output_;
};

template <typename Callback>
DeathResult run_child(Callback callback) {
    static int counter = 0;
    const auto stamp = std::chrono::high_resolution_clock::now()
                           .time_since_epoch()
                           .count();
    const std::filesystem::path path =
        std::filesystem::temp_directory_path() /
        ("gcta_reml_optimizer_edges_" + std::to_string(getpid()) + "_" +
         std::to_string(stamp) + "_" + std::to_string(counter++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    DeathResult result;
    if (child < 0) {
        result.status_ = -1;
        return result;
    }
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        callback();
        _exit(0);
    }
    if (waitpid(child, &result.status_, 0) != child) result.status_ = -1;
    std::ifstream input(path, std::ios::binary);
    result.output_ = strip_ansi(std::string((std::istreambuf_iterator<char>(input)),
                                            std::istreambuf_iterator<char>()));
    input.close();
    std::error_code error;
    std::filesystem::remove(path, error);
    return result;
}

bool expect_fatal(const DeathResult& death, const std::string& message,
                  const std::string& label) {
    if (!check(WIFEXITED(death.status_) && WEXITSTATUS(death.status_) != 0,
               label + ": child did not exit with a failure (status " +
                   std::to_string(death.status_) + ")\n" + death.output_)) {
        return false;
    }
    if (death.output_.find(message) != std::string::npos) return true;
    std::cerr << label << ": missing [" << message << "] (status " << death.status_
              << ", " << death.output_.size() << " bytes)\n"
              << death.output_ << std::endl;
    return false;
}

template <typename Scalar>
bool test_fatal_information_update(const DenseFixture& fixture, bool within_family,
                                   const std::string& label) {
    DenseFixture singular = fixture;
    const std::size_t zero_position = within_family ? 0 : 1;
    singular.components_[zero_position] = Eigen::MatrixXd::Zero(
        singular.components_[zero_position].rows(),
        singular.components_[zero_position].cols());
    reml_optimizer::UnivariateOptions options = base_options(1, 1);
    const DeathResult death = run_child([&]() {
        const Outcome<Scalar> outcome =
            run_dense<Scalar>(singular, {0.7, 0.3}, true, true, options,
                              within_family, false);
        (void)outcome;
    });
    return expect_fatal(death, "the information matrix is not invertible.", label);
}

template <typename Scalar>
bool test_fatal_information_update_bivariate(const BivariateFixture& fixture,
                                             const std::string& label) {
    BivariateFixture singular = fixture;
    singular.components_.assign(2, Eigen::MatrixXd::Zero(
                                       singular.phenotype_.size(),
                                       singular.phenotype_.size()));
    singular.components_[0] = Eigen::MatrixXd::Identity(
        singular.phenotype_.size(), singular.phenotype_.size());
    singular.indices_ = {0, 1};
    singular.names_ = {"V(G)", "V(e)"};
    singular.layout_ = bivariate_reml::CorrelationLayout{{}, {}, {}};
    reml_optimizer::UnivariateOptions options = base_options(1, 1);
    const DeathResult death = run_child([&]() {
        const Outcome<Scalar> outcome =
            run_sparse<Scalar>(singular, {0.7, 0.3}, true, true, true, options,
                               false);
        (void)outcome;
    });
    return expect_fatal(death, "the information matrix is not invertible.", label);
}

template <typename Scalar>
bool test_fatal_ai_failure(const DenseFixture& fixture, bool within_family,
                           const std::string& label) {
    DenseFixture singular = fixture;
    const std::size_t zero_position = within_family ? 0 : 1;
    singular.components_[zero_position] = Eigen::MatrixXd::Zero(
        singular.components_[zero_position].rows(),
        singular.components_[zero_position].cols());
    reml_optimizer::UnivariateOptions options = base_options(0, 1);
    const DeathResult death = run_child([&]() {
        const Outcome<Scalar> outcome =
            run_dense<Scalar>(singular, {0.7, 0.3}, true, true, options,
                              within_family, false);
        (void)outcome;
    });
    return expect_fatal(death, "the information matrix is not invertible.", label);
}

template <typename Scalar>
bool test_fatal_ai_failure_bivariate(const BivariateFixture& fixture,
                                     const std::string& label) {
    BivariateFixture singular = fixture;
    singular.components_.assign(2, Eigen::MatrixXd::Zero(
                                       singular.phenotype_.size(),
                                       singular.phenotype_.size()));
    singular.components_[0] = Eigen::MatrixXd::Identity(
        singular.phenotype_.size(), singular.phenotype_.size());
    singular.indices_ = {0, 1};
    singular.names_ = {"V(G)", "V(e)"};
    singular.layout_ = bivariate_reml::CorrelationLayout{{}, {}, {}};
    reml_optimizer::UnivariateOptions options = base_options(0, 1);
    const DeathResult death = run_child([&]() {
        const Outcome<Scalar> outcome =
            run_sparse<Scalar>(singular, {0.7, 0.3}, true, true, true, options,
                               false);
        (void)outcome;
    });
    return expect_fatal(death, "the information matrix is not invertible.", label);
}

template <typename Scalar>
bool test_fatal_singular_variance(const std::string& label) {
    const DenseFixture fixture = singular_variance_fixture();
    reml_optimizer::UnivariateOptions options = base_options(2, 1);
    const DeathResult death = run_child([&]() {
        const Outcome<Scalar> outcome =
            run_dense<Scalar>(fixture, {0.7, 0.5, 0.0}, true, true, options,
                              false, false);
        (void)outcome;
    });
    return expect_fatal(death, "V matrix is not positive-definite.", label);
}

template <typename Scalar>
bool test_fatal_constrained_run(const DenseFixture& fixture, bool within_family,
                                const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(2, 1);
    options.allow_constrained_run_ = false;
    const DeathResult death = run_child([&]() {
        const Outcome<Scalar> outcome = run_dense<Scalar>(
            fixture, {-0.1, -0.1, 3.0}, true, false, options, within_family, false);
        (void)outcome;
    });
    return expect_fatal(death,
                        "analysis stopped because more than half of the variance components are constrained.",
                        label);
}

template <typename Scalar>
bool test_fatal_constrained_run_bivariate(const BivariateFixture& fixture,
                                          const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(2, 1);
    options.allow_constrained_run_ = false;
    const DeathResult death = run_child([&]() {
        const Outcome<Scalar> outcome = run_sparse<Scalar>(
            fixture, {-0.1, -0.1, 0.3}, true, false, true, options, false);
        (void)outcome;
    });
    return expect_fatal(death,
                        "analysis stopped because more than half of the variance components are constrained.",
                        label);
}

template <typename Scalar>
bool test_fatal_no_convergence(const DenseFixture& fixture, bool within_family,
                               const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(0, 2);
    const DeathResult death = run_child([&]() {
        const Outcome<Scalar> outcome =
            run_dense<Scalar>(fixture, {0.7, 0.3}, true, true, options,
                              within_family, false);
        (void)outcome;
    });
    return expect_fatal(death,
                        "Log-likelihood not converged (stop after 2 iteractions).",
                        label);
}

template <typename Scalar>
bool test_fatal_no_convergence_bivariate(const BivariateFixture& fixture,
                                         const std::string& label) {
    reml_optimizer::UnivariateOptions options = base_options(0, 2);
    const DeathResult death = run_child([&]() {
        const Outcome<Scalar> outcome =
            run_sparse<Scalar>(fixture, {0.7, 0.3}, true, true, true, options,
                               false);
        (void)outcome;
    });
    return expect_fatal(death,
                        "Log-likelihood not converged (stop after 2 iteractions).",
                        label);
}
#endif

template <typename Scalar>
bool run_all(const std::string& suffix) {
    const DenseFixture mixed = mixed_fixture();
    const DenseFixture fixed_point = fixed_point_fixture();
    const DenseFixture constraint = constraint_fixture();
    const BivariateFixture bivariate_mixed = bivariate_mixed_fixture();
    const BivariateFixture bivariate_fixed_point = bivariate_fixed_point_fixture();
    const BivariateFixture bivariate_half_constraint =
        bivariate_half_constraint_fixture();
    bool passed = true;

    if (!test_fisher_scoring<Scalar>(mixed, {0.7, 0.3}, false,
                                     "fisher univariate " + suffix)) {
        passed = false;
    }
    if (!test_fisher_scoring<Scalar>(mixed, {0.7, 0.3}, true,
                                     "fisher within-family " + suffix)) {
        passed = false;
    }
    if (!test_fisher_scoring_bivariate<Scalar>(bivariate_mixed, {0.7, 0.3},
                                               "fisher bivariate " + suffix)) {
        passed = false;
    }
    if (!test_em_warm_up<Scalar>(mixed, {0.7, 0.3}, false,
                                 "EM warm-up univariate " + suffix)) {
        passed = false;
    }
    if (!test_em_warm_up<Scalar>(mixed, {0.7, 0.3}, true,
                                 "EM warm-up within-family " + suffix)) {
        passed = false;
    }
    if (!test_em_warm_up_bivariate<Scalar>(bivariate_mixed, {0.7, 0.3},
                                           "EM warm-up bivariate " + suffix)) {
        passed = false;
    }
    if (!test_converged_em<Scalar>(fixed_point, false,
                                   "converged EM univariate " + suffix)) {
        passed = false;
    }
    if (!test_converged_em<Scalar>(fixed_point, true,
                                   "converged EM within-family " + suffix)) {
        passed = false;
    }
    if (!test_converged_em_bivariate<Scalar>(bivariate_fixed_point,
                                             "converged EM bivariate " + suffix)) {
        passed = false;
    }
    if (!test_second_iteration<Scalar>(fixed_point, false,
                                       "second iteration univariate " + suffix)) {
        passed = false;
    }
    if (!test_second_iteration<Scalar>(fixed_point, true,
                                       "second iteration within-family " + suffix)) {
        passed = false;
    }
    if (!test_second_iteration_bivariate<Scalar>(
            bivariate_fixed_point, "second iteration bivariate " + suffix)) {
        passed = false;
    }
    if (!test_not_converged_warning<Scalar>(mixed, false,
                                            "not converged univariate " + suffix)) {
        passed = false;
    }
    if (!test_not_converged_warning<Scalar>(mixed, true,
                                            "not converged within-family " + suffix)) {
        passed = false;
    }
    if (!test_not_converged_warning_bivariate<Scalar>(
            bivariate_mixed, "not converged bivariate " + suffix)) {
        passed = false;
    }
    if (!test_fixed_variance<Scalar>(mixed, false,
                                     "fixed variance univariate " + suffix)) {
        passed = false;
    }
    if (!test_fixed_variance<Scalar>(mixed, true,
                                     "fixed variance within-family " + suffix)) {
        passed = false;
    }
    if (!test_fixed_variance_bivariate<Scalar>(bivariate_mixed,
                                               "fixed variance bivariate " + suffix)) {
        passed = false;
    }
    if (!test_constrained_warning<Scalar>(constraint, false,
                                          "constrained univariate " + suffix)) {
        passed = false;
    }
    if (!test_constrained_warning<Scalar>(constraint, true,
                                          "constrained within-family " + suffix)) {
        passed = false;
    }
    if (!test_constrained_warning_bivariate<Scalar>(
            bivariate_half_constraint, "constrained bivariate " + suffix)) {
        passed = false;
    }
    if (!test_force_information_failure<Scalar>(mixed, false, 1,
                                                "Fisher information failure univariate " + suffix)) {
        passed = false;
    }
    if (!test_force_information_failure<Scalar>(mixed, true, 1,
                                                "Fisher information failure within-family " + suffix)) {
        passed = false;
    }
    if (!test_force_information_failure_bivariate<Scalar>(
            bivariate_mixed, 1, "Fisher information failure bivariate " + suffix)) {
        passed = false;
    }
    if (!test_force_information_failure<Scalar>(mixed, false, 0,
                                                "AI information failure univariate " + suffix)) {
        passed = false;
    }
    if (!test_force_information_failure<Scalar>(mixed, true, 0,
                                                "AI information failure within-family " + suffix)) {
        passed = false;
    }
    if (!test_force_information_failure_bivariate<Scalar>(
            bivariate_mixed, 0, "AI information failure bivariate " + suffix)) {
        passed = false;
    }
    if (!test_information_preset<Scalar>(mixed, false,
                                         "information preset univariate " + suffix)) {
        passed = false;
    }
    if (!test_information_preset<Scalar>(mixed, true,
                                         "information preset within-family " + suffix)) {
        passed = false;
    }
#ifndef _WIN32
    if (!test_fatal_information_update<Scalar>(mixed, false,
                                               "fatal Fisher information univariate " + suffix)) {
        passed = false;
    }
    if (!test_fatal_information_update<Scalar>(mixed, true,
                                               "fatal Fisher information within-family " + suffix)) {
        passed = false;
    }
    if (!test_fatal_information_update_bivariate<Scalar>(
            bivariate_mixed, "fatal Fisher information bivariate " + suffix)) {
        passed = false;
    }
    if (!test_fatal_ai_failure<Scalar>(mixed, false,
                                       "fatal AI information univariate " + suffix)) {
        passed = false;
    }
    if (!test_fatal_ai_failure<Scalar>(mixed, true,
                                       "fatal AI information within-family " + suffix)) {
        passed = false;
    }
    if (!test_fatal_ai_failure_bivariate<Scalar>(
            bivariate_mixed, "fatal AI information bivariate " + suffix)) {
        passed = false;
    }
    if (!test_fatal_singular_variance<Scalar>("fatal singular V " + suffix)) {
        passed = false;
    }
    if (!test_fatal_constrained_run<Scalar>(constraint, false,
                                            "fatal constrained univariate " + suffix)) {
        passed = false;
    }
    if (!test_fatal_constrained_run<Scalar>(constraint, true,
                                            "fatal constrained within-family " + suffix)) {
        passed = false;
    }
    if (!test_fatal_constrained_run_bivariate<Scalar>(
            bivariate_half_constraint, "fatal constrained bivariate " + suffix)) {
        passed = false;
    }
    if (!test_fatal_no_convergence<Scalar>(mixed, false,
                                           "fatal non-convergence univariate " + suffix)) {
        passed = false;
    }
    if (!test_fatal_no_convergence<Scalar>(mixed, true,
                                           "fatal non-convergence within-family " + suffix)) {
        passed = false;
    }
    if (!test_fatal_no_convergence_bivariate<Scalar>(
            bivariate_mixed, "fatal non-convergence bivariate " + suffix)) {
        passed = false;
    }
#endif
    return passed;
}

} // namespace

int main() {
    bool passed = true;
    if (!run_all<float>("float")) {
        std::cerr << "float optimizer edge checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<double>("double")) {
        std::cerr << "double optimizer edge checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
