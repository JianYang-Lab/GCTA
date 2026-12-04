#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLInversion.h"
#include "analysis/reml/REMLOptimizer.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
using Vector = reml_optimizer::Vector<Scalar>;

template <typename Scalar>
Vector<Scalar> make_vector(std::initializer_list<double> values) {
    Vector<Scalar> result(static_cast<int>(values.size()));
    int index = 0;
    for (double value : values) result[index++] = static_cast<Scalar>(value);
    return result;
}

// Independent restatement of the relative squared norm, used to establish the
// threshold fixture values without calling the module under test.
template <typename Scalar>
Scalar relative_squared_norm(const Vector<Scalar>& current, const Vector<Scalar>& previous) {
    auto squared_difference = static_cast<Scalar>(0);
    auto squared_current = static_cast<Scalar>(0);
    const int num_components = static_cast<int>(current.size());
    for (int i = 0; i < num_components; i++) {
        const Scalar difference = current[i] - previous[i];
        squared_difference += difference * difference;
        squared_current += current[i] * current[i];
    }
    return squared_difference / squared_current;
}

template <typename Scalar>
bool expect_converged(const Vector<Scalar>& current, const Vector<Scalar>& previous,
                      double dlog_l, bool expected, const char* label) {
    const bool actual = reml_optimizer::has_converged(current, previous, dlog_l);
    if (actual == expected) return true;
    std::cerr << label << ": expected " << (expected ? "true" : "false")
              << " but got " << (actual ? "true" : "false") << " for dlogL=" << dlog_l
              << std::endl;
    return false;
}

struct LikelihoodCase {
    double logdet_covariates_;
    double logdet_variance_;
    double projected_phenotype_;
    double expected_;
    const char* label_;
};

bool test_restricted_log_likelihood() {
    // Each expected value is the hand-computed restricted log likelihood
    // -0.5 * (logdetCovariates + logdetVariance + projectedPhenotype).
    const LikelihoodCase cases[] = {
        {1.5, 2.25, -4.0, 0.125, "direct known value"},
        {-3.5, 0.75, 2.25, 0.25, "negative logdetCovariates"},
        {1e16, -1e16, 1.0, -0.5, "left-to-right addition order"},
    };
    for (const LikelihoodCase& test_case : cases) {
        const double actual = reml_optimizer::restricted_log_likelihood(
            test_case.logdet_covariates_, test_case.logdet_variance_,
            test_case.projected_phenotype_);
        if (!check(actual == test_case.expected_, test_case.label_)) {
            std::cerr << "  inputs: " << test_case.logdet_covariates_ << ", "
                      << test_case.logdet_variance_ << ", "
                      << test_case.projected_phenotype_ << "; actual " << actual
                      << ", expected " << test_case.expected_ << std::endl;
            return false;
        }
    }
    return true;
}

bool test_nonnegative_likelihood_ratio() {
    double ratio = reml_optimizer::nonnegative_likelihood_ratio(-100.0, -102.5);
    if (!check(ratio == 5.0, "positive likelihood ratio differs")) return false;

    // Reversing the subtraction would give -5 and clamp to zero here.
    ratio = reml_optimizer::nonnegative_likelihood_ratio(-100.0, -95.0);
    if (!check(ratio == 0.0 && !std::signbit(ratio), "negative likelihood ratio was not clamped")) {
        return false;
    }

    ratio = reml_optimizer::nonnegative_likelihood_ratio(-100.0, -100.0);
    if (!check(ratio == 0.0 && !std::signbit(ratio), "equal likelihoods did not give positive zero")) {
        return false;
    }

    // An exact signed-zero difference is not negative, so it must survive the
    // clamp as negative zero rather than being replaced by +0.
    ratio = reml_optimizer::nonnegative_likelihood_ratio(-0.0, 0.0);
    if (!check(ratio == 0.0 && std::signbit(ratio), "signed-zero likelihood ratio was not preserved")) {
        return false;
    }
    return true;
}

template <typename Scalar>
bool test_convergence_relative_threshold() {
    const Vector<Scalar> current = make_vector<Scalar>({0.0, 1.0});
    const Vector<Scalar> equal = make_vector<Scalar>({1e-4, 1.0});
    const Vector<Scalar> below = make_vector<Scalar>(
        {static_cast<double>(std::nextafter(static_cast<Scalar>(1e-4),
                                            static_cast<Scalar>(0))),
         1.0});
    const Vector<Scalar> above = make_vector<Scalar>(
        {static_cast<double>(std::nextafter(
             static_cast<Scalar>(1e-4), std::numeric_limits<Scalar>::infinity())),
         1.0});

    const Scalar equal_ratio = relative_squared_norm(current, equal);
    if constexpr (std::is_same<Scalar, double>::value) {
        // The difference is exactly 1e-4 and the current norm is 1, so the
        // manual relative squared norm is exactly 1e-8.
        if (!check(equal_ratio == 1e-8, "double relative norm is not exactly 1e-8")) return false;
    } else {
        // float(1e-4)^2 is below the double threshold; exact equality is only
        // representable in the double case.
        if (!check(static_cast<double>(equal_ratio) < 1e-8,
                   "float relative norm is not below 1e-8")) return false;
    }
    if (!check(relative_squared_norm(current, below) < 1e-8,
               "relative norm just below 1e-8 is not below threshold")) return false;
    if (!check(relative_squared_norm(current, above) > 1e-8,
               "relative norm just above 1e-8 is not above threshold")) return false;

    if constexpr (std::is_same<Scalar, double>::value) {
        if (!expect_converged(current, equal, 0.0, false,
                              "relative norm equal to 1e-8 must not converge")) return false;
    } else {
        if (!expect_converged(current, equal, 0.0, true,
                              "float relative norm below 1e-8 must converge")) return false;
    }
    if (!expect_converged(current, below, 0.0, true,
                          "relative norm below 1e-8 must converge")) return false;
    if (!expect_converged(current, above, 0.0, false,
                          "relative norm above 1e-8 must not converge")) return false;
    return true;
}

template <typename Scalar>
bool test_convergence_likelihood_thresholds() {
    const Vector<Scalar> current = make_vector<Scalar>({0.25, -0.5, 0.75});
    const Vector<Scalar> previous = current;
    if (!check(relative_squared_norm(current, previous) == static_cast<Scalar>(0),
               "stable fixture has a nonzero relative norm")) return false;

    const double below1e4 = std::nextafter(1e-4, 0.0);
    const double above1e4 = std::nextafter(1e-4, std::numeric_limits<double>::infinity());
    const double below1e2 = std::nextafter(1e-2, 0.0);
    const double above1e2 = std::nextafter(1e-2, std::numeric_limits<double>::infinity());

    if (!expect_converged(current, previous, 0.0, true,
                          "zero log-likelihood change must converge")) return false;
    if (!expect_converged(current, previous, below1e4, true,
                          "positive dlogL just below 1e-4 must converge")) return false;
    if (!expect_converged(current, previous, 1e-4, false,
                          "positive dlogL equal to 1e-4 must not converge")) return false;
    if (!expect_converged(current, previous, above1e4, false,
                          "positive dlogL just above 1e-4 must not converge")) return false;
    if (!expect_converged(current, previous, -below1e4, true,
                          "negative dlogL just below 1e-4 must converge")) return false;
    if (!expect_converged(current, previous, -1e-4, true,
                          "negative dlogL equal to 1e-4 must converge")) return false;
    if (!expect_converged(current, previous, -above1e4, true,
                          "negative dlogL just above 1e-4 must converge")) return false;

    if (!expect_converged(current, previous, 1e-3, false,
                          "positive intermediate dlogL must not converge")) return false;
    if (!expect_converged(current, previous, -1e-3, true,
                          "negative intermediate dlogL must converge")) return false;

    if (!expect_converged(current, previous, below1e2, false,
                          "positive dlogL just below 1e-2 must not converge")) return false;
    if (!expect_converged(current, previous, -below1e2, true,
                          "negative dlogL just below 1e-2 must converge")) return false;
    if (!expect_converged(current, previous, 1e-2, false,
                          "positive dlogL equal to 1e-2 must not converge")) return false;
    if (!expect_converged(current, previous, -1e-2, false,
                          "negative dlogL equal to 1e-2 must not converge")) return false;
    if (!expect_converged(current, previous, above1e2, false,
                          "positive dlogL just above 1e-2 must not converge")) return false;
    if (!expect_converged(current, previous, -above1e2, false,
                          "negative dlogL just above 1e-2 must not converge")) return false;
    return true;
}

template <typename Scalar>
bool test_convergence_requires_both_conditions() {
    const Vector<Scalar> current = make_vector<Scalar>({0.0, 1.0});
    const Vector<Scalar> moved = make_vector<Scalar>(
        {static_cast<double>(std::nextafter(
             static_cast<Scalar>(1e-4), std::numeric_limits<Scalar>::infinity())),
         1.0});
    const Vector<Scalar> stable = current;

    if (!check(relative_squared_norm(current, moved) > 1e-8,
               "moved fixture is not above the relative threshold")) return false;
    if (!expect_converged(current, moved, 0.0, false,
                          "relative change above 1e-8 must prevent convergence")) return false;
    if (!expect_converged(current, moved, -1e-3, false,
                          "relative change above 1e-8 must prevent convergence despite dlogL")) {
        return false;
    }
    if (!expect_converged(current, stable, 1e-3, false,
                          "likelihood change above 1e-4 must prevent convergence")) return false;
    return true;
}

struct DriverFixture {
    std::vector<Eigen::MatrixXd> components_;
    std::vector<int> indices_;
    std::vector<std::string> names_;
    Eigen::MatrixXd covariates_;
    Eigen::VectorXd phenotype_;
};

DriverFixture two_component_fixture() {
    DriverFixture fixture;
    fixture.components_.resize(3);
    fixture.components_[0] = (Eigen::MatrixXd(4, 4) << 1.0, 0.2, 0.1, 0.0,
                              0.2, 1.1, 0.3, 0.1,
                              0.1, 0.3, 0.9, 0.2,
                              0.0, 0.1, 0.2, 1.2)
                                 .finished();
    // Deliberately unused: the component indices skip this position.
    fixture.components_[1] = 0.5 * Eigen::MatrixXd::Identity(4, 4);
    fixture.components_[2] = (Eigen::MatrixXd(4, 4) << 1.3, 0.1, 0.0, 0.2,
                              0.1, 0.8, 0.2, 0.0,
                              0.0, 0.2, 1.4, 0.1,
                              0.2, 0.0, 0.1, 0.7)
                                 .finished();
    fixture.indices_ = {0, 2};
    fixture.names_ = {"V(G1)", "unused", "V(G2)"};
    fixture.covariates_ = Eigen::MatrixXd::Ones(4, 1);
    fixture.phenotype_ = (Eigen::VectorXd(4) << 1.2, -0.4, 0.7, 2.1).finished();
    return fixture;
}

DriverFixture five_component_fixture() {
    DriverFixture fixture;
    fixture.components_.resize(5);
    fixture.components_[0] = 0.4 * Eigen::MatrixXd::Identity(5, 5);
    fixture.components_[1] = (Eigen::MatrixXd(5, 5) << 1.0, 0.15, 0.05, 0.0, 0.1,
                              0.15, 1.2, 0.2, 0.05, 0.0,
                              0.05, 0.2, 0.9, 0.1, 0.05,
                              0.0, 0.05, 0.1, 1.1, 0.15,
                              0.1, 0.0, 0.05, 0.15, 1.0)
                                 .finished();
    fixture.components_[2] = 0.6 * Eigen::MatrixXd::Identity(5, 5);
    fixture.components_[3] = (Eigen::MatrixXd(5, 5) << 1.3, 0.1, 0.0, 0.2, 0.05,
                              0.1, 0.8, 0.2, 0.0, 0.1,
                              0.0, 0.2, 1.4, 0.1, 0.0,
                              0.2, 0.0, 0.1, 0.7, 0.1,
                              0.05, 0.1, 0.0, 0.1, 1.2)
                                 .finished();
    fixture.components_[4] = 0.75 * Eigen::MatrixXd::Identity(5, 5);
    fixture.indices_ = {1, 3};
    fixture.names_ = {"unused0", "V(G1)", "unused2", "V(G2)", "unused4"};
    fixture.covariates_ = Eigen::MatrixXd::Ones(5, 1);
    fixture.phenotype_ = (Eigen::VectorXd(5) << 0.8, -1.1, 0.4, 1.6, -0.3).finished();
    return fixture;
}

DriverFixture single_component_fixture() {
    DriverFixture fixture;
    fixture.components_.resize(1);
    fixture.components_[0] = Eigen::MatrixXd::Identity(3, 3);
    fixture.indices_ = {0};
    fixture.names_ = {"V(e)"};
    fixture.covariates_ = Eigen::MatrixXd::Ones(3, 1);
    fixture.phenotype_ = (Eigen::VectorXd(3) << 1.0, -1.0, 0.0).finished();
    return fixture;
}

struct DriverOracle {
    Eigen::MatrixXd inverse_v_;
    Eigen::MatrixXd inverse_vx_;
    Eigen::MatrixXd inverse_xt_vx_;
    Eigen::MatrixXd projection_;
    Eigen::MatrixXd py_;
    Eigen::MatrixXd ai_information_;
    Eigen::MatrixXd fisher_information_;
    Eigen::VectorXd traces_;
    Eigen::VectorXd scores_;
    double log_likelihood_ = 0.0;
};

// Independent restatement of covarianceMatrix, its inverse and log determinant, P and its
// determinants, Py, and the AI/Fisher matrices from their definitions.
DriverOracle build_oracle(const DriverFixture& fixture, const Eigen::VectorXd& variance) {
    const auto sample_count = static_cast<int>(fixture.covariates_.rows());
    const auto component_count = static_cast<int>(fixture.indices_.size());
    DriverOracle oracle;

    Eigen::MatrixXd covariance_matrix = Eigen::MatrixXd::Zero(sample_count, sample_count);
    for (int i = 0; i < component_count; i++) {
        covariance_matrix += variance[i] * fixture.components_[fixture.indices_[i]];
    }
    oracle.inverse_v_ = covariance_matrix.inverse();
    const double logdet_v = covariance_matrix.ldlt().vectorD().array().log().sum();
    oracle.inverse_vx_ = oracle.inverse_v_ * fixture.covariates_;
    const Eigen::MatrixXd xt_vi_x = fixture.covariates_.transpose() * oracle.inverse_vx_;
    const double logdet_x = std::log(xt_vi_x(0, 0));
    // The legacy slot named Xt_Vi_X_i holds its inverse after calcu_P.
    oracle.inverse_xt_vx_ = xt_vi_x.inverse();
    oracle.projection_ = oracle.inverse_v_ - oracle.inverse_vx_ * oracle.inverse_xt_vx_ * oracle.inverse_vx_.transpose();
    oracle.py_ = oracle.projection_ * fixture.phenotype_;
    oracle.log_likelihood_ = -0.5 * (logdet_x + logdet_v + (fixture.phenotype_.transpose() * oracle.py_)(0, 0));

    Eigen::MatrixXd a_py(sample_count, component_count);
    oracle.traces_.resize(component_count);
    oracle.scores_.resize(component_count);
    oracle.ai_information_.resize(component_count, component_count);
    oracle.fisher_information_.resize(component_count, component_count);
    for (int i = 0; i < component_count; i++) {
        const Eigen::MatrixXd& component = fixture.components_[fixture.indices_[i]];
        a_py.col(i) = component * oracle.py_;
        oracle.traces_(i) = (oracle.projection_ * component).trace();
        oracle.scores_(i) = (oracle.py_.transpose() * component * oracle.py_)(0, 0);
    }
    for (int i = 0; i < component_count; i++) {
        for (int j = 0; j < component_count; j++) {
            oracle.ai_information_(i, j) = 0.5 * (a_py.col(i).transpose() * oracle.projection_ * a_py.col(j))(0, 0);
            oracle.fisher_information_(i, j) = (oracle.projection_ * fixture.components_[fixture.indices_[i]] * oracle.projection_ * fixture.components_[fixture.indices_[j]]).trace();
        }
    }
    return oracle;
}

template <typename Scalar>
std::vector<reml_optimizer::Matrix<Scalar>> cast_components(const DriverFixture& fixture) {
    std::vector<reml_optimizer::Matrix<Scalar>> components(fixture.components_.size());
    for (size_t i = 0; i < fixture.components_.size(); i++) {
        components[i] = fixture.components_[i].template cast<Scalar>();
    }
    return components;
}

template <typename Scalar>
reml_optimizer::Vector<Scalar> cast_vector(const Eigen::VectorXd& values) {
    reml_optimizer::Vector<Scalar> result(values.size());
    const int num_values = static_cast<int>(values.size());
    for (int i = 0; i < num_values; i++) result[i] = static_cast<Scalar>(values[i]);
    return result;
}

template <typename Actual, typename Expected>
bool expect_close(const Actual& actual, const Expected& expected, double tolerance,
                  const char* label) {
    const Eigen::MatrixXd actual_double = actual.template cast<double>();
    const Eigen::MatrixXd expected_double = expected.template cast<double>();
    if (actual_double.rows() != expected_double.rows() || actual_double.cols() != expected_double.cols()) {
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
bool expect_exact(const Actual& actual, const Expected& expected, const char* label) {
    const Eigen::MatrixXd actual_double = actual.template cast<double>();
    const Eigen::MatrixXd expected_double = expected.template cast<double>();
    if (actual_double.rows() != expected_double.rows() || actual_double.cols() != expected_double.cols()) {
        std::cerr << label << ": shape mismatch" << std::endl;
        return false;
    }
    if ((actual_double.array() == expected_double.array()).all()) return true;
    std::cerr << label << ": values differ" << std::endl;
    return false;
}

bool expect_double(double actual, double expected, double tolerance, const char* label) {
    const double scale = std::max(1.0, std::fabs(expected));
    if (std::fabs(actual - expected) <= tolerance * scale) return true;
    std::cerr << label << ": actual " << actual << ", expected " << expected << std::endl;
    return false;
}

template <typename Scalar>
double driver_tolerance() {
    return std::is_same<Scalar, double>::value ? 1e-8 : 1e-4;
}

template <typename Scalar>
bool test_fixed_variance_driver() {
    const DriverFixture fixture = two_component_fixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(2) << 0.55, 0.35).finished();
    const DriverOracle oracle = build_oracle(fixture, initial);
    const double tolerance = driver_tolerance<Scalar>();

    const std::vector<reml_optimizer::Matrix<Scalar>> components =
        cast_components<Scalar>(fixture);
    const reml_optimizer::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_optimizer::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    reml_optimizer::Vector<Scalar> variance = cast_vector<Scalar>(initial);
    const reml_optimizer::Vector<Scalar> initial_variance = variance;
    const reml_optimizer::UnivariateInput<Scalar> input{
        components, fixture.indices_, covariates, phenotype, fixture.names_, 0.8, true, true};

    reml_optimizer::UnivariateOptions options;
    options.method_ = 0;
    options.max_iterations_ = 1;
    options.fixed_variance_ = true;
    options.allow_constrained_run_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    reml_optimizer::Matrix<Scalar> inverse_v;
    reml_optimizer::Matrix<Scalar> projection;
    reml_optimizer::Matrix<Scalar> inverse_vx;
    reml_optimizer::Matrix<Scalar> inverse_xt_vx;
    reml_optimizer::Matrix<Scalar> information;
    reml_optimizer::Vector<Scalar> py;
    const reml_optimizer::UnivariateResult result = reml_optimizer::run_univariate(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information,
        py, variance);

    if (!expect_exact(variance, initial_variance,
                      "fixed variance was not restored exactly")) return false;
    if (!check(result.method_ == 0, "fixed-variance run changed the method")) return false;
    if (!check(!result.information_not_invertible_,
               "fixed-variance run unexpectedly flagged information failure")) return false;
    if (!expect_close(inverse_v, oracle.inverse_v_, tolerance, "fixed inverse V")) return false;
    if (!expect_close(inverse_vx, oracle.inverse_vx_, tolerance, "fixed Vi_X")) return false;
    if (!expect_close(inverse_xt_vx, oracle.inverse_xt_vx_, tolerance, "fixed Xt_Vi_X_i")) {
        return false;
    }
    if (!expect_close(projection, oracle.projection_, tolerance, "fixed P")) return false;
    if (!expect_close(py, oracle.py_, tolerance, "fixed Py")) return false;
    if (!expect_close(information, oracle.ai_information_.inverse(), tolerance,
                      "fixed AI information")) return false;
    return expect_double(result.log_likelihood_, oracle.log_likelihood_, tolerance,
                         "fixed log likelihood");
}

template <typename Scalar>
bool test_em_warm_up_driver() {
    const DriverFixture fixture = five_component_fixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(2) << 0.45, 0.3).finished();
    const DriverOracle oracle = build_oracle(fixture, initial);
    const double tolerance = driver_tolerance<Scalar>();

    Eigen::VectorXd expected = initial;
    const int num_components = static_cast<int>(initial.size());
    for (int i = 0; i < num_components; i++) {
        expected[i] = initial[i] - initial[i] * initial[i] * (oracle.traces_[i] - oracle.scores_[i]) / fixture.covariates_.rows();
    }

    const std::vector<reml_optimizer::Matrix<Scalar>> components =
        cast_components<Scalar>(fixture);
    const reml_optimizer::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_optimizer::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    reml_optimizer::Vector<Scalar> variance = cast_vector<Scalar>(initial);
    const reml_optimizer::UnivariateInput<Scalar> input{
        components, fixture.indices_, covariates, phenotype, fixture.names_, 0.8, false, true};

    reml_optimizer::UnivariateOptions options;
    options.method_ = 0;
    options.max_iterations_ = 1;
    options.allow_constrained_run_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    reml_optimizer::Matrix<Scalar> inverse_v;
    reml_optimizer::Matrix<Scalar> projection;
    reml_optimizer::Matrix<Scalar> inverse_vx;
    reml_optimizer::Matrix<Scalar> inverse_xt_vx;
    reml_optimizer::Matrix<Scalar> information =
        reml_optimizer::Matrix<Scalar>::Constant(2, 2, static_cast<Scalar>(123.0));
    const reml_optimizer::Matrix<Scalar> untouched_information = information;
    reml_optimizer::Vector<Scalar> py;
    const reml_optimizer::UnivariateResult result = reml_optimizer::run_univariate(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information,
        py, variance);

    if (!check(result.method_ == 2, "maxIter=1 EM warm-up did not leave method 2")) {
        return false;
    }
    if (!check(!result.information_not_invertible_,
               "EM warm-up unexpectedly flagged information failure")) return false;
    if (!expect_close(variance, expected, tolerance, "EM warm-up update")) return false;
    if (!expect_close(py, oracle.py_, tolerance, "EM warm-up Py")) return false;
    if (!expect_exact(information, untouched_information,
                      "EM warm-up without convergence touched Hi")) return false;
    if (!expect_close(projection, oracle.projection_, tolerance, "EM warm-up P")) return false;
    return expect_double(result.log_likelihood_, oracle.log_likelihood_, tolerance,
                         "EM warm-up log likelihood");
}

template <typename Scalar>
bool test_prior_one_step_ai_driver() {
    const DriverFixture fixture = two_component_fixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(2) << 0.6, 0.4).finished();
    const DriverOracle oracle = build_oracle(fixture, initial);
    const double tolerance = driver_tolerance<Scalar>();

    Eigen::VectorXd scores = oracle.scores_;
    const int num_components = static_cast<int>(scores.size());
    for (int i = 0; i < num_components; i++) {
        scores[i] = -0.5 * (oracle.traces_[i] - scores[i]);
    }
    const Eigen::VectorXd expected = initial + 0.316 * (oracle.ai_information_.inverse() * scores);

    const std::vector<reml_optimizer::Matrix<Scalar>> components =
        cast_components<Scalar>(fixture);
    const reml_optimizer::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_optimizer::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    reml_optimizer::Vector<Scalar> variance = cast_vector<Scalar>(initial);
    const reml_optimizer::UnivariateInput<Scalar> input{
        components, fixture.indices_, covariates, phenotype, fixture.names_, 0.8, true, true};

    reml_optimizer::UnivariateOptions options;
    options.method_ = 0;
    options.max_iterations_ = 1;
    options.allow_constrained_run_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    reml_optimizer::Matrix<Scalar> inverse_v;
    reml_optimizer::Matrix<Scalar> projection;
    reml_optimizer::Matrix<Scalar> inverse_vx;
    reml_optimizer::Matrix<Scalar> inverse_xt_vx;
    reml_optimizer::Matrix<Scalar> information;
    reml_optimizer::Vector<Scalar> py;
    const reml_optimizer::UnivariateResult result = reml_optimizer::run_univariate(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information,
        py, variance);

    if (!check(result.method_ == 0, "prior one-step AI changed the method")) return false;
    if (!check(!result.information_not_invertible_,
               "prior one-step AI unexpectedly flagged information failure")) return false;
    if (!expect_close(variance, expected, tolerance, "prior one-step AI update")) return false;
    if (!expect_close(py, oracle.py_, tolerance, "prior one-step AI Py")) return false;
    if (!expect_close(information, oracle.ai_information_.inverse(), tolerance,
                      "prior one-step AI information")) return false;
    return expect_double(result.log_likelihood_, oracle.log_likelihood_, tolerance,
                         "prior one-step log likelihood");
}

template <typename Scalar>
bool test_converged_em_driver() {
    const DriverFixture fixture = single_component_fixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(1) << 1.0).finished();
    const DriverOracle oracle = build_oracle(fixture, initial);
    const double tolerance = driver_tolerance<Scalar>();

    const std::vector<reml_optimizer::Matrix<Scalar>> components =
        cast_components<Scalar>(fixture);
    const reml_optimizer::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_optimizer::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    reml_optimizer::Vector<Scalar> variance = cast_vector<Scalar>(initial);
    const reml_optimizer::UnivariateInput<Scalar> input{
        components, fixture.indices_, covariates, phenotype, fixture.names_, 0.8, false, true};

    // The fixture is an exact EM fixed point: trace(P A) equals Py' A Py, so
    // the second iteration converges and the final EM path must install
    // 2 * inverse(Fisher information).
    reml_optimizer::UnivariateOptions options;
    options.method_ = 2;
    options.max_iterations_ = 2;
    options.allow_constrained_run_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    reml_optimizer::Matrix<Scalar> inverse_v;
    reml_optimizer::Matrix<Scalar> projection;
    reml_optimizer::Matrix<Scalar> inverse_vx;
    reml_optimizer::Matrix<Scalar> inverse_xt_vx;
    reml_optimizer::Matrix<Scalar> information;
    reml_optimizer::Vector<Scalar> py;
    const reml_optimizer::UnivariateResult result = reml_optimizer::run_univariate(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information,
        py, variance);

    if (!check(result.method_ == 2, "converged EM changed the method")) return false;
    if (!check(!result.information_not_invertible_,
               "converged EM unexpectedly flagged information failure")) return false;
    if (!expect_close(variance, initial, tolerance, "converged EM variance")) return false;
    if (!expect_close(information, 2.0 * oracle.fisher_information_.inverse(), tolerance,
                      "converged EM final information")) return false;
    return expect_double(result.log_likelihood_, oracle.log_likelihood_, tolerance,
                         "converged EM log likelihood");
}

template <typename Scalar>
using Sparse = bivariate_reml::Sparse<Scalar>;

template <typename Scalar>
using Components = bivariate_reml::Components<Scalar>;

// A two-trait fixture with two individuals per trait. Component 6 is an unused
// decoy; the bivariate model selects components 0..5 through componentIndices.
struct BivariateFixture {
    std::vector<Eigen::MatrixXd> components_;
    std::vector<int> indices_;
    std::vector<int> reduced_indices_;
    std::vector<std::string> names_;
    Eigen::MatrixXd covariates_;
    Eigen::VectorXd phenotype_;
    bivariate_reml::CorrelationLayout layout_;
    bivariate_reml::CorrelationLayout reduced_layout_;
};

BivariateFixture bivariate_fixture() {
    const int per_trait = 6;
    const int sample_count = 2 * per_trait;
    BivariateFixture fixture;
    fixture.components_.assign(7, Eigen::MatrixXd::Zero(sample_count, sample_count));
    for (int i = 0; i < per_trait; i++) {
        for (int j = 0; j < per_trait; j++) {
            fixture.components_[0](i, j) =
                std::pow(0.35, std::abs(i - j)) + (i == j ? 0.05 : 0.0);
            fixture.components_[1](per_trait + i, per_trait + j) =
                std::pow(0.25, std::abs(i - j)) + (i == j ? 0.05 : 0.0);
            const double cross =
                0.2 * ((i + 1) * (j + 2) % 5) / 5.0 + (i == j ? 0.3 : 0.0);
            fixture.components_[2](i, per_trait + j) = cross;
            fixture.components_[2](per_trait + j, i) = cross;
        }
    }
    fixture.components_[3].topLeftCorner(per_trait, per_trait) =
        Eigen::MatrixXd::Identity(per_trait, per_trait);
    fixture.components_[4].bottomRightCorner(per_trait, per_trait) =
        Eigen::MatrixXd::Identity(per_trait, per_trait);
    fixture.components_[5].topRightCorner(per_trait, per_trait) =
        Eigen::MatrixXd::Identity(per_trait, per_trait);
    fixture.components_[5].bottomLeftCorner(per_trait, per_trait) =
        Eigen::MatrixXd::Identity(per_trait, per_trait);
    for (int i = 0; i < sample_count; i++) {
        fixture.components_[6](i, i) = 2.0 + i;
    }
    fixture.indices_ = {0, 1, 2, 3, 4, 5};
    fixture.reduced_indices_ = {0, 1, 3, 4, 5};
    fixture.names_ = {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12",
                      "V(e)_tr1", "V(e)_tr2", "C(e)_tr12"};
    fixture.covariates_ = Eigen::MatrixXd::Zero(sample_count, 2);
    fixture.covariates_.topLeftCorner(per_trait, 1).setOnes();
    fixture.covariates_.bottomRightCorner(per_trait, 1).setOnes();
    fixture.phenotype_ = (Eigen::VectorXd(12) << 0.5, -0.2, 1.1, 0.3, 0.9, -0.7,
                          0.4, 0.8, -0.3, 1.2, 0.1, -0.6)
                             .finished();
    fixture.layout_ = bivariate_reml::CorrelationLayout{{0, 3}, {1, 4}, {2, 5}};
    fixture.reduced_layout_ = bivariate_reml::CorrelationLayout{{0, 2}, {1, 3}, {4}};
    return fixture;
}

// A within-family fixture with two relatedness components that carry
// off-diagonal entries and an identity residual. Component indices are
// non-contiguous so the sparse order is exercised independently of the
// storage order.
struct WithinFamilyFixture {
    std::vector<Eigen::MatrixXd> components_;
    std::vector<int> indices_;
    std::vector<std::string> names_;
    Eigen::MatrixXd covariates_;
    Eigen::VectorXd phenotype_;
};

WithinFamilyFixture within_family_fixture() {
    WithinFamilyFixture fixture;
    fixture.components_.resize(5);
    // Unused decoy at position 0.
    fixture.components_[0] = 0.5 * Eigen::MatrixXd::Identity(4, 4);
    fixture.components_[1] = (Eigen::MatrixXd(4, 4) << 1.0, 0.2, 0.1, 0.0,
                              0.2, 1.1, 0.3, 0.1,
                              0.1, 0.3, 0.9, 0.2,
                              0.0, 0.1, 0.2, 1.2)
                                 .finished();
    // Unused decoy at position 2.
    fixture.components_[2] = 0.25 * Eigen::MatrixXd::Identity(4, 4);
    fixture.components_[3] = (Eigen::MatrixXd(4, 4) << 1.3, 0.1, 0.0, 0.2,
                              0.1, 0.8, 0.2, 0.0,
                              0.0, 0.2, 1.4, 0.1,
                              0.2, 0.0, 0.1, 0.7)
                                 .finished();
    fixture.components_[4] = Eigen::MatrixXd::Identity(4, 4);
    fixture.indices_ = {1, 3, 4};
    fixture.names_ = {"unused0", "V(G1)", "unused2", "V(G2)", "V(e)"};
    fixture.covariates_ = Eigen::MatrixXd::Ones(4, 1);
    fixture.phenotype_ = (Eigen::VectorXd(4) << 1.2, -0.4, 0.7, 2.1).finished();
    return fixture;
}

template <typename Scalar>
Sparse<Scalar> make_sparse_component(const Eigen::MatrixXd& dense) {
    Sparse<Scalar> sparse(dense.rows(), dense.cols());
    for (int i = 0; i < dense.rows(); i++) {
        for (int j = 0; j < dense.cols(); j++) {
            if (dense(i, j) != 0.0) {
                sparse.coeffRef(i, j) = static_cast<Scalar>(dense(i, j));
            }
        }
    }
    sparse.makeCompressed();
    return sparse;
}

template <typename Scalar>
Components<Scalar> make_sparse_components(
    const std::vector<Eigen::MatrixXd>& components) {
    Components<Scalar> result(components.size());
    for (size_t i = 0; i < components.size(); i++) {
        result[i] = make_sparse_component<Scalar>(components[i]);
    }
    return result;
}

template <typename Scalar>
Eigen::MatrixXd dense_sparse_component(const Sparse<Scalar>& sparse) {
    Eigen::MatrixXd dense = Eigen::MatrixXd::Zero(sparse.rows(), sparse.cols());
    for (int k = 0; k < sparse.outerSize(); k++) {
        for (typename Sparse<Scalar>::InnerIterator it(sparse, k); it; ++it) {
            dense(it.row(), it.col()) = static_cast<double>(it.value());
        }
    }
    return dense;
}

template <typename Scalar>
bool expect_sparse_close(const Components<Scalar>& actual,
                         const std::vector<Eigen::MatrixXd>& expected,
                         double tolerance, const char* label) {
    if (actual.size() != expected.size()) {
        std::cerr << label << ": component counts differ" << std::endl;
        return false;
    }
    for (size_t k = 0; k < actual.size(); k++) {
        if (!expect_close(dense_sparse_component(actual[k]), expected[k], tolerance,
                          label)) {
            std::cerr << "  component " << k << std::endl;
            return false;
        }
    }
    return true;
}

// Independent dense restatement of the bivariate driver state at one variance
// vector: covarianceMatrix, Vi, P, Py, the log determinants and the AI matrices.
struct BivariateOracle {
    Eigen::MatrixXd inverse_v_;
    Eigen::MatrixXd inverse_vx_;
    Eigen::MatrixXd inverse_xt_vx_;
    Eigen::MatrixXd projection_;
    Eigen::VectorXd py_;
    Eigen::MatrixXd ai_information_;
    Eigen::VectorXd traces_;
    Eigen::VectorXd scores_;
    double log_likelihood_ = 0.0;
};

BivariateOracle build_bivariate_oracle(const std::vector<Eigen::MatrixXd>& components,
                                       const std::vector<int>& component_indices,
                                       const Eigen::MatrixXd& covariates,
                                       const Eigen::VectorXd& phenotype,
                                       const Eigen::VectorXd& variance) {
    const auto sample_count = static_cast<int>(phenotype.size());
    const auto component_count = static_cast<int>(component_indices.size());
    BivariateOracle oracle;

    Eigen::MatrixXd covariance_matrix = Eigen::MatrixXd::Zero(sample_count, sample_count);
    for (int i = 0; i < component_count; i++) {
        covariance_matrix += variance[i] * components[component_indices[i]];
    }
    oracle.inverse_v_ = covariance_matrix.inverse();
    oracle.inverse_vx_ = oracle.inverse_v_ * covariates;
    const Eigen::MatrixXd xt_vi_x = covariates.transpose() * oracle.inverse_vx_;
    oracle.inverse_xt_vx_ = xt_vi_x.inverse();
    oracle.projection_ = oracle.inverse_v_ - oracle.inverse_vx_ * oracle.inverse_xt_vx_ * oracle.inverse_vx_.transpose();
    oracle.py_ = oracle.projection_ * phenotype;
    oracle.log_likelihood_ = -0.5 * (std::log(std::fabs(xt_vi_x.determinant())) + std::log(std::fabs(covariance_matrix.determinant())) + (phenotype.transpose() * oracle.py_)(0, 0));

    Eigen::MatrixXd a_py(sample_count, component_count);
    oracle.traces_.resize(component_count);
    oracle.scores_.resize(component_count);
    oracle.ai_information_.resize(component_count, component_count);
    for (int i = 0; i < component_count; i++) {
        const Eigen::MatrixXd& component = components[component_indices[i]];
        a_py.col(i) = component * oracle.py_;
        oracle.traces_(i) = (oracle.projection_ * component).trace();
        oracle.scores_(i) = (oracle.py_.transpose() * component * oracle.py_)(0, 0);
    }
    for (int i = 0; i < component_count; i++) {
        for (int j = 0; j < component_count; j++) {
            oracle.ai_information_(i, j) = 0.5 * (a_py.col(i).transpose() * oracle.projection_ * a_py.col(j))(0, 0);
        }
    }
    return oracle;
}

// Independent dense restatement of the within-family driver state at one
// variance vector. The within-family inverse is covarianceMatrix^-1 times the last selected
// component, which is the identity residual in the fixture.
struct WithinFamilyOracle {
    Eigen::MatrixXd inverse_v_;
    Eigen::MatrixXd inverse_vx_;
    Eigen::MatrixXd inverse_xt_vx_;
    Eigen::MatrixXd projection_;
    Eigen::VectorXd py_;
    Eigen::MatrixXd ai_information_;
    Eigen::VectorXd traces_;
    Eigen::VectorXd scores_;
    double log_likelihood_ = 0.0;
};

WithinFamilyOracle build_within_family_oracle(
    const std::vector<Eigen::MatrixXd>& components,
    const std::vector<int>& component_indices,
    const Eigen::MatrixXd& covariates,
    const Eigen::VectorXd& phenotype,
    const Eigen::VectorXd& variance) {
    const auto sample_count = static_cast<int>(phenotype.size());
    const auto component_count = static_cast<int>(component_indices.size());
    WithinFamilyOracle oracle;

    Eigen::MatrixXd covariance_matrix = Eigen::MatrixXd::Zero(sample_count, sample_count);
    for (int i = 0; i < component_count; i++) {
        covariance_matrix += variance[i] * components[component_indices[i]];
    }
    const Eigen::MatrixXd inverse = covariance_matrix.inverse();
    oracle.inverse_v_ = inverse * components[component_indices.back()];
    const double logdet_v = covariance_matrix.ldlt().vectorD().array().log().sum();
    oracle.inverse_vx_ = oracle.inverse_v_ * covariates;
    const Eigen::MatrixXd xt_vi_x = covariates.transpose() * oracle.inverse_vx_;
    const double logdet_x = std::log(xt_vi_x(0, 0));
    oracle.inverse_xt_vx_ = xt_vi_x.inverse();
    oracle.projection_ = oracle.inverse_v_ - oracle.inverse_vx_ * oracle.inverse_xt_vx_ * oracle.inverse_vx_.transpose();
    oracle.py_ = oracle.projection_ * phenotype;
    oracle.log_likelihood_ = -0.5 * (logdet_x + logdet_v + (phenotype.transpose() * oracle.py_)(0, 0));

    Eigen::MatrixXd a_py(sample_count, component_count);
    oracle.traces_.resize(component_count);
    oracle.scores_.resize(component_count);
    oracle.ai_information_.resize(component_count, component_count);
    for (int i = 0; i < component_count; i++) {
        const Eigen::MatrixXd& component = components[component_indices[i]];
        a_py.col(i) = component * oracle.py_;
        oracle.traces_(i) = (oracle.projection_ * component).trace();
        oracle.scores_(i) = (oracle.py_.transpose() * component * oracle.py_)(0, 0);
    }
    for (int i = 0; i < component_count; i++) {
        for (int j = 0; j < component_count; j++) {
            oracle.ai_information_(i, j) = 0.5 * (a_py.col(i).transpose() * oracle.projection_ * a_py.col(j))(0, 0);
        }
    }
    return oracle;
}

// Independent restatement of the fixed-correlation component rebuild from the
// original components and the current reduced-layout variances.
std::vector<Eigen::MatrixXd> fixed_correlation_components(
    const std::vector<Eigen::MatrixXd>& original_components,
    const bivariate_reml::CorrelationLayout& reduced_layout,
    const bivariate_reml::CorrelationLayout& original_layout,
    const std::vector<double>& fixed_values,
    const Eigen::VectorXd& variance) {
    std::vector<Eigen::MatrixXd> updated = original_components;
    for (std::size_t i = 0; i < fixed_values.size(); i++) {
        const double g1 = variance[reduced_layout.trait1_[i]];
        const double g2 = variance[reduced_layout.trait2_[i]];
        const int trait1 = original_layout.trait1_[i];
        const int trait2 = original_layout.trait2_[i];
        const int covariance = original_layout.covariance_[i];
        updated[trait1] = original_components[trait1] + original_components[covariance] * (0.5 * fixed_values[i] * std::sqrt(g2 / g1));
        updated[trait2] = original_components[trait2] + original_components[covariance] * (0.5 * fixed_values[i] * std::sqrt(g1 / g2));
    }
    return updated;
}

// Literal legacy bending of one 2x2 variance-covariance matrix, overlapping the
// module only in Eigen's eigensolver.
template <typename Scalar>
Eigen::Matrix<Scalar, 2, 2> constrained_block(
    const Eigen::Matrix<Scalar, 2, 2>& block, double diagonal_scale) {
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix<Scalar, 2, 2>> eigensolver(block);
    Eigen::Matrix<Scalar, 2, 1> values = eigensolver.eigenvalues();
    if (values.minCoeff() > static_cast<Scalar>(0.0)) return block;

    const double original_mean = values.mean();
    double sum = 0.0;
    double last_negative = 0.0;
    const int num_values = static_cast<int>(values.size());
    for (int i = 0; i < num_values; i++) {
        if (values[i] >= 0) continue;
        sum += static_cast<double>(values[i]);
        last_negative = -static_cast<double>(values[i]);
    }
    const double weight = sum * sum / diagonal_scale + 1.0;
    for (int i = 0; i < num_values; i++) {
        if (values[i] >= 0) continue;
        values[i] = static_cast<Scalar>(last_negative * (sum - values[i]) * (sum - values[i]) / weight);
    }
    values *= static_cast<Scalar>(original_mean / values.mean());
    return eigensolver.eigenvectors() * values.asDiagonal() * eigensolver.eigenvectors().transpose();
}

template <typename Scalar>
Eigen::Matrix<Scalar, Eigen::Dynamic, 1> constrain_correlation_oracle(
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> values,
    const bivariate_reml::CorrelationLayout& layout,
    bool ignore_residual_covariance, double diagonal_scale) {
    const auto covariance_count = static_cast<int>(layout.covariance_.size());
    int offset = static_cast<int>(layout.trait1_.size()) - covariance_count;
    if (ignore_residual_covariance) offset--;
    for (int position = covariance_count - 1; position >= 0; position--) {
        const int variance_position = position + offset;
        Eigen::Matrix<Scalar, 2, 2> block;
        block(0, 0) = values[layout.trait1_[variance_position]];
        block(1, 1) = values[layout.trait2_[variance_position]];
        block(0, 1) = block(1, 0) = values[layout.covariance_[position]];
        const Eigen::Matrix<Scalar, 2, 2> constrained =
            constrained_block(block, diagonal_scale);
        values[layout.trait1_[variance_position]] = constrained(0, 0);
        values[layout.trait2_[variance_position]] = constrained(1, 1);
        values[layout.covariance_[position]] = constrained(0, 1);
    }
    return values;
}

// Literal legacy constrain_varcmp for the bivariate branch. Delta is shared by
// both traits and the marker uses the local loop index.
template <typename Scalar>
Eigen::Matrix<Scalar, Eigen::Dynamic, 1> constrain_variance_oracle(
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> values,
    const std::vector<int>& trait1, const std::vector<int>& trait2,
    double phenotypic_variance) {
    const double floor_value = phenotypic_variance * 1e-6;
    double delta = 0.0;
    int count = 0;
    std::vector<int> constrained(values.size(), 0);
    for (std::size_t i = 0; i < trait1.size(); i++) {
        const int position = trait1[i];
        if (values[position] < static_cast<Scalar>(0.0)) {
            delta += floor_value - static_cast<double>(values[position]);
            values[position] = static_cast<Scalar>(floor_value);
            constrained[i] = 1;
            count++;
        }
    }
    delta /= (trait1.size() - count);
    for (std::size_t i = 0; i < trait1.size(); i++) {
        const int position = trait1[i];
        if (constrained[position] < 1 && static_cast<double>(values[position]) > delta) {
            values[position] -= static_cast<Scalar>(delta);
        }
    }

    count = 0;
    for (std::size_t i = 0; i < trait2.size(); i++) {
        const int position = trait2[i];
        if (values[position] < static_cast<Scalar>(0.0)) {
            delta += floor_value - static_cast<double>(values[position]);
            values[position] = static_cast<Scalar>(floor_value);
            constrained[i] = 1;
            count++;
        }
    }
    delta /= (trait2.size() - count);
    for (std::size_t i = 0; i < trait2.size(); i++) {
        const int position = trait2[i];
        if (constrained[position] < 1 && static_cast<double>(values[position]) > delta) {
            values[position] -= static_cast<Scalar>(delta);
        }
    }
    return values;
}

template <typename Scalar>
bool test_bivariate_fixed_variance_driver() {
    const BivariateFixture fixture = bivariate_fixture();
    const Eigen::VectorXd initial =
        (Eigen::VectorXd(6) << 0.6, 0.4, 0.1, 0.25, 0.3, 0.08).finished();
    const BivariateOracle oracle = build_bivariate_oracle(
        fixture.components_, fixture.indices_, fixture.covariates_,
        fixture.phenotype_, initial);
    const double tolerance = driver_tolerance<Scalar>();

    Components<Scalar> components =
        make_sparse_components<Scalar>(fixture.components_);
    const reml_optimizer::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_optimizer::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    reml_optimizer::Vector<Scalar> variance = cast_vector<Scalar>(initial);
    const reml_optimizer::Vector<Scalar> initial_variance = variance;
    const std::vector<double> fixed_values;
    Components<Scalar> original_components;
    bivariate_reml::CorrelationLayout layout = fixture.layout_;
    int v_inverse_method = 0;
    const reml_optimizer::BivariateInput<Scalar> input{
        components, fixture.indices_, layout, covariates, phenotype,
        fixture.names_, 0.5, true, true, false, true, false, layout, fixed_values,
        original_components, v_inverse_method};

    reml_optimizer::UnivariateOptions options;
    options.method_ = 0;
    options.max_iterations_ = 1;
    options.fixed_variance_ = true;
    options.allow_constrained_run_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    reml_optimizer::Matrix<Scalar> inverse_v;
    reml_optimizer::Matrix<Scalar> projection;
    reml_optimizer::Matrix<Scalar> inverse_vx;
    reml_optimizer::Matrix<Scalar> inverse_xt_vx;
    reml_optimizer::Matrix<Scalar> information;
    reml_optimizer::Vector<Scalar> py;
    const reml_optimizer::UnivariateResult result = reml_optimizer::run_bivariate(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information,
        py, variance);

    if (!expect_exact(variance, initial_variance,
                      "fixed bivariate variance was not restored exactly")) return false;
    if (!check(result.method_ == 0, "fixed bivariate run changed the method")) return false;
    if (!check(!result.information_not_invertible_,
               "fixed bivariate run flagged information failure")) return false;
    if (!check(v_inverse_method == 0,
               "fixed bivariate run did not keep the Cholesky method")) return false;
    if (!expect_sparse_close(components, fixture.components_, tolerance,
                             "fixed bivariate run changed the sparse components")) {
        return false;
    }
    if (!expect_close(inverse_v, oracle.inverse_v_, tolerance, "fixed bivariate inverse V")) {
        return false;
    }
    if (!expect_close(inverse_vx, oracle.inverse_vx_, tolerance, "fixed bivariate Vi_X")) {
        return false;
    }
    if (!expect_close(inverse_xt_vx, oracle.inverse_xt_vx_, tolerance,
                      "fixed bivariate Xt_Vi_X_i")) return false;
    if (!expect_close(projection, oracle.projection_, tolerance, "fixed bivariate P")) {
        return false;
    }
    if (!expect_close(py, oracle.py_, tolerance, "fixed bivariate Py")) return false;
    if (!expect_close(information, oracle.ai_information_.inverse(), tolerance,
                      "fixed bivariate AI information")) return false;
    return expect_double(result.log_likelihood_, oracle.log_likelihood_, tolerance,
                         "fixed bivariate log likelihood");
}

template <typename Scalar>
bool test_bivariate_fixed_correlation_driver() {
    const BivariateFixture fixture = bivariate_fixture();
    const std::vector<double> fixed_values{0.5};
    const Eigen::VectorXd first_initial =
        (Eigen::VectorXd(5) << 0.6, 0.4, 0.3, 0.35, 0.1).finished();
    const Eigen::VectorXd second_initial =
        (Eigen::VectorXd(5) << 0.5, 0.55, 0.28, 0.4, 0.12).finished();
    const double tolerance = driver_tolerance<Scalar>();

    const std::vector<Eigen::MatrixXd> first_updated = fixed_correlation_components(
        fixture.components_, fixture.reduced_layout_, fixture.layout_, fixed_values,
        first_initial);
    const std::vector<Eigen::MatrixXd> second_updated = fixed_correlation_components(
        fixture.components_, fixture.reduced_layout_, fixture.layout_, fixed_values,
        second_initial);
    const BivariateOracle first_oracle = build_bivariate_oracle(
        first_updated, fixture.reduced_indices_, fixture.covariates_,
        fixture.phenotype_, first_initial);
    const BivariateOracle second_oracle = build_bivariate_oracle(
        second_updated, fixture.reduced_indices_, fixture.covariates_,
        fixture.phenotype_, second_initial);

    Components<Scalar> components =
        make_sparse_components<Scalar>(fixture.components_);
    const Components<Scalar> original_components = components;
    const reml_optimizer::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_optimizer::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    bivariate_reml::CorrelationLayout reduced_layout = fixture.reduced_layout_;
    bivariate_reml::CorrelationLayout original_layout = fixture.layout_;
    int v_inverse_method = 0;
    const reml_optimizer::BivariateInput<Scalar> input{
        components, fixture.reduced_indices_, reduced_layout, covariates, phenotype,
        fixture.names_, 0.5, true, true, false, true, true, original_layout,
        fixed_values, original_components, v_inverse_method};

    reml_optimizer::UnivariateOptions options;
    options.method_ = 0;
    options.max_iterations_ = 1;
    options.allow_constrained_run_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    reml_optimizer::Matrix<Scalar> inverse_v;
    reml_optimizer::Matrix<Scalar> projection;
    reml_optimizer::Matrix<Scalar> inverse_vx;
    reml_optimizer::Matrix<Scalar> inverse_xt_vx;
    reml_optimizer::Matrix<Scalar> information;
    reml_optimizer::Vector<Scalar> py;
    reml_optimizer::Vector<Scalar> variance = cast_vector<Scalar>(first_initial);
    const reml_optimizer::UnivariateResult first_result = reml_optimizer::run_bivariate(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information,
        py, variance);

    if (!check(first_result.method_ == 0,
               "fixed-rG run changed the method")) return false;
    if (!expect_sparse_close(components, first_updated, tolerance,
                             "fixed-rG components were not updated before V")) {
        return false;
    }
    if (!expect_close(inverse_v, first_oracle.inverse_v_, tolerance,
                      "fixed-rG inverse V")) return false;
    if (!expect_close(inverse_vx, first_oracle.inverse_vx_, tolerance,
                      "fixed-rG Vi_X")) return false;
    if (!expect_close(inverse_xt_vx, first_oracle.inverse_xt_vx_, tolerance,
                      "fixed-rG Xt_Vi_X_i")) return false;
    if (!expect_close(projection, first_oracle.projection_, tolerance,
                      "fixed-rG P")) return false;
    if (!expect_close(py, first_oracle.py_, tolerance, "fixed-rG Py")) return false;
    if (!expect_close(information, first_oracle.ai_information_.inverse(), tolerance,
                      "fixed-rG AI information")) return false;
    if (!expect_double(first_result.log_likelihood_, first_oracle.log_likelihood_,
                       tolerance, "fixed-rG log likelihood")) return false;

    // The second call starts from the components rebuilt by the first call.
    // Rebuilding from the original components must reproduce the second
    // oracle; accumulating the second increment on the first result must not.
    variance = cast_vector<Scalar>(second_initial);
    const reml_optimizer::UnivariateResult second_result = reml_optimizer::run_bivariate(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information,
        py, variance);
    if (!check(second_result.method_ == 0,
               "second fixed-rG run changed the method")) return false;
    if (!expect_sparse_close(components, second_updated, tolerance,
                             "second fixed-rG update accumulated the first")) {
        return false;
    }
    if (!expect_close(inverse_v, second_oracle.inverse_v_, tolerance,
                      "second fixed-rG inverse V")) return false;
    if (!expect_double(second_result.log_likelihood_, second_oracle.log_likelihood_,
                       tolerance, "second fixed-rG log likelihood")) return false;

    std::vector<Eigen::MatrixXd> accumulated = first_updated;
    accumulated[fixture.layout_.trait1_[0]] = first_updated[fixture.layout_.trait1_[0]] + fixture.components_[fixture.layout_.covariance_[0]] * (0.5 * fixed_values[0] * std::sqrt(second_initial[fixture.reduced_layout_.trait2_[0]] / second_initial[fixture.reduced_layout_.trait1_[0]]));
    const double accumulation_difference =
        (accumulated[fixture.layout_.trait1_[0]] - second_updated[fixture.layout_.trait1_[0]])
            .norm();
    if (!check(accumulation_difference > tolerance,
               "fixed-rG fixture does not distinguish accumulation")) return false;

    // The orchestration must leave the original components and layout alone.
    if (!expect_sparse_close(original_components, fixture.components_, tolerance,
                             "fixed-rG original components were mutated")) return false;
    return check(original_layout.trait1_ == fixture.layout_.trait1_ && original_layout.trait2_ == fixture.layout_.trait2_ && original_layout.covariance_ == fixture.layout_.covariance_,
                 "fixed-rG original layout was mutated");
}

template <typename Scalar>
bool test_bivariate_no_constraint_keeps_correlation() {
    const BivariateFixture fixture = bivariate_fixture();
    const Eigen::VectorXd initial =
        (Eigen::VectorXd(6) << 1.40003024, 0.268828396, 1.11819132,
         0.109914976, 0.58271447, 0.889680179)
            .finished();
    const double tolerance = driver_tolerance<Scalar>();
    const BivariateOracle oracle = build_bivariate_oracle(
        fixture.components_, fixture.indices_, fixture.covariates_,
        fixture.phenotype_, initial);

    Eigen::VectorXd unconstrained = initial;
    const int num_components = static_cast<int>(initial.size());
    for (int i = 0; i < num_components; i++) {
        unconstrained[i] = initial[i] - initial[i] * initial[i] * (oracle.traces_[i] - oracle.scores_[i]) / fixture.phenotype_.size();
    }
    bool has_negative_variance = false;
    for (std::size_t i = 0; i < fixture.layout_.trait1_.size(); i++) {
        if (unconstrained[fixture.layout_.trait1_[i]] < 0.0 || unconstrained[fixture.layout_.trait2_[i]] < 0.0) {
            has_negative_variance = true;
        }
    }
    if (!check(has_negative_variance,
               "no-constraint fixture has no negative variance component")) {
        return false;
    }

    const reml_optimizer::Vector<Scalar> unconstrained_scalar =
        cast_vector<Scalar>(unconstrained);
    const reml_optimizer::Vector<Scalar> expected = constrain_correlation_oracle(
        unconstrained_scalar, fixture.layout_, false, 0.01);
    const reml_optimizer::Vector<Scalar> variance_constrained =
        constrain_correlation_oracle(
            constrain_variance_oracle(
                unconstrained_scalar, fixture.layout_.trait1_,
                fixture.layout_.trait2_, 0.5),
            fixture.layout_, false, 0.01);

    if (!check(static_cast<double>((expected - unconstrained_scalar).norm()) > 1e-6,
               "no-constraint fixture did not exercise the correlation constraint")) {
        return false;
    }
    if (!check(static_cast<double>((expected - variance_constrained).norm()) > 1e-6,
               "no-constraint fixture cannot distinguish the variance constraint")) {
        return false;
    }

    Components<Scalar> components =
        make_sparse_components<Scalar>(fixture.components_);
    const reml_optimizer::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_optimizer::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    reml_optimizer::Vector<Scalar> variance = cast_vector<Scalar>(initial);
    bivariate_reml::CorrelationLayout layout = fixture.layout_;
    const std::vector<double> fixed_values;
    Components<Scalar> original_components;
    int v_inverse_method = 0;
    const reml_optimizer::BivariateInput<Scalar> input{
        components, fixture.indices_, layout, covariates, phenotype,
        fixture.names_, 0.5, true, true, false, false, false, layout, fixed_values,
        original_components, v_inverse_method};

    reml_optimizer::UnivariateOptions options;
    options.method_ = 2;
    options.max_iterations_ = 1;
    options.allow_constrained_run_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    reml_optimizer::Matrix<Scalar> inverse_v;
    reml_optimizer::Matrix<Scalar> projection;
    reml_optimizer::Matrix<Scalar> inverse_vx;
    reml_optimizer::Matrix<Scalar> inverse_xt_vx;
    reml_optimizer::Matrix<Scalar> information =
        reml_optimizer::Matrix<Scalar>::Constant(6, 6, static_cast<Scalar>(123.0));
    const reml_optimizer::Matrix<Scalar> untouched_information = information;
    reml_optimizer::Vector<Scalar> py;
    const reml_optimizer::UnivariateResult result = reml_optimizer::run_bivariate(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information,
        py, variance);

    if (!check(v_inverse_method == 1,
               "non-PD bivariate run did not switch to the LU method")) return false;
    if (!expect_close(variance, expected, tolerance,
                      "no-constraint run lost the correlation constraint")) return false;
    if (!check(static_cast<double>((variance - variance_constrained).norm()) > 0.1,
               "no-constraint run applied the variance constraint")) {
        return false;
    }
    if (!expect_close(py, oracle.py_, tolerance, "no-constraint EM Py")) return false;
    if (!expect_exact(information, untouched_information,
                      "no-constraint EM touched the information matrix")) return false;
    if (!expect_double(result.log_likelihood_, oracle.log_likelihood_, tolerance,
                       "no-constraint EM log likelihood")) return false;

    // Disabling both constraints must reproduce the unconstrained EM update.
    bivariate_reml::CorrelationLayout free_layout = fixture.layout_;
    const reml_optimizer::BivariateInput<Scalar> free_input{
        components, fixture.indices_, free_layout, covariates, phenotype,
        fixture.names_, 0.5, true, true, false, true, false, free_layout,
        fixed_values, original_components, v_inverse_method};
    variance = cast_vector<Scalar>(initial);
    information = untouched_information;
    const reml_optimizer::UnivariateResult free_result = reml_optimizer::run_bivariate(
        free_input, options, inverse_v, projection, inverse_vx, inverse_xt_vx,
        information, py, variance);
    if (!expect_close(variance, unconstrained_scalar, tolerance,
                      "no-constraint run applied a constraint")) return false;
    return expect_double(free_result.log_likelihood_, oracle.log_likelihood_, tolerance,
                         "unconstrained EM log likelihood");
}

// Literal legacy constrain_varcmp for the univariate branch, which is also the
// within-family path.
template <typename Scalar>
Eigen::Matrix<Scalar, Eigen::Dynamic, 1> constrain_univariate_oracle(
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> values, double phenotypic_variance) {
    const double floor_value = phenotypic_variance * 1e-6;
    double delta = 0.0;
    int count = 0;
    std::vector<int> constrained(values.size(), 0);
    const int num_values = static_cast<int>(values.size());
    for (int i = 0; i < num_values; i++) {
        if (values[i] < static_cast<Scalar>(0.0)) {
            delta += floor_value - static_cast<double>(values[i]);
            values[i] = static_cast<Scalar>(floor_value);
            constrained[i] = 1;
            count++;
        }
    }
    delta /= (values.size() - count);
    for (int i = 0; i < num_values; i++) {
        if (constrained[i] < 1 && static_cast<double>(values[i]) > delta) {
            values[i] -= static_cast<Scalar>(delta);
        }
    }
    return values;
}

template <typename Scalar>
bool test_within_family_fixed_variance_driver() {
    const WithinFamilyFixture fixture = within_family_fixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(3) << 0.55, 0.35, 0.8).finished();
    const WithinFamilyOracle oracle = build_within_family_oracle(
        fixture.components_, fixture.indices_, fixture.covariates_,
        fixture.phenotype_, initial);
    const double tolerance = driver_tolerance<Scalar>();

    Components<Scalar> components =
        make_sparse_components<Scalar>(fixture.components_);
    const reml_optimizer::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_optimizer::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    reml_optimizer::Vector<Scalar> variance = cast_vector<Scalar>(initial);
    const reml_optimizer::Vector<Scalar> initial_variance = variance;
    // Within-family uses the univariate constraint and has no correlation
    // constraint; noConstraint keeps this fixture free of both.
    const reml_optimizer::WithinFamilyInput<Scalar> input{
        components, fixture.indices_, covariates, phenotype, fixture.names_, 0.5, true, true};

    reml_optimizer::UnivariateOptions options;
    options.method_ = 0;
    options.max_iterations_ = 1;
    options.fixed_variance_ = true;
    options.allow_constrained_run_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    reml_optimizer::Matrix<Scalar> inverse_v;
    reml_optimizer::Matrix<Scalar> projection;
    reml_optimizer::Matrix<Scalar> inverse_vx;
    reml_optimizer::Matrix<Scalar> inverse_xt_vx;
    reml_optimizer::Matrix<Scalar> information;
    reml_optimizer::Vector<Scalar> py;
    const reml_optimizer::UnivariateResult result = reml_optimizer::run_within_family(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information,
        py, variance);

    if (!expect_exact(variance, initial_variance,
                      "fixed within-family variance was not restored exactly")) {
        return false;
    }
    if (!check(result.method_ == 0, "fixed within-family run changed the method")) {
        return false;
    }
    if (!check(!result.information_not_invertible_,
               "fixed within-family run flagged information failure")) return false;
    if (!expect_sparse_close(components, fixture.components_, tolerance,
                             "fixed within-family run changed the sparse components")) {
        return false;
    }
    if (!expect_close(inverse_v, oracle.inverse_v_, tolerance,
                      "fixed within-family inverse V")) return false;
    if (!expect_close(inverse_vx, oracle.inverse_vx_, tolerance,
                      "fixed within-family Vi_X")) return false;
    if (!expect_close(inverse_xt_vx, oracle.inverse_xt_vx_, tolerance,
                      "fixed within-family Xt_Vi_X_i")) return false;
    if (!expect_close(projection, oracle.projection_, tolerance,
                      "fixed within-family P")) return false;
    if (!expect_close(py, oracle.py_, tolerance, "fixed within-family Py")) return false;
    if (!expect_close(information, oracle.ai_information_.inverse(), tolerance,
                      "fixed within-family AI information")) return false;
    if (!expect_double(result.log_likelihood_, oracle.log_likelihood_, tolerance,
                       "fixed within-family log likelihood")) return false;

    // The within-family driver must use the univariate variance constraint and
    // never a bivariate correlation constraint. A one-iteration AI run whose
    // update drives the second component negative exercises that path; the
    // fixture has no correlation layout at all.
    const Eigen::VectorXd constraint_initial =
        (Eigen::VectorXd(3) << 0.001, 0.001, 0.1).finished();
    const WithinFamilyOracle constraint_oracle = build_within_family_oracle(
        fixture.components_, fixture.indices_, fixture.covariates_,
        fixture.phenotype_, constraint_initial);
    const Eigen::VectorXd constraint_scores =
        -0.5 * (constraint_oracle.traces_ - constraint_oracle.scores_);
    const Eigen::VectorXd unconstrained = constraint_initial + 0.316 * (constraint_oracle.ai_information_.inverse() * constraint_scores);
    if (!check(unconstrained.minCoeff() < 0.0,
               "within-family constraint fixture has no negative update")) {
        return false;
    }
    const reml_optimizer::Vector<Scalar> unconstrained_scalar =
        cast_vector<Scalar>(unconstrained);
    const reml_optimizer::Vector<Scalar> constrained =
        constrain_univariate_oracle(unconstrained_scalar, 0.5);
    if (!check(static_cast<double>((unconstrained_scalar - constrained).norm()) > 1e-6,
               "within-family constraint fixture cannot distinguish the constraint")) {
        return false;
    }

    reml_optimizer::Vector<Scalar> constrained_variance =
        cast_vector<Scalar>(constraint_initial);
    const reml_optimizer::WithinFamilyInput<Scalar> constrained_input{
        components, fixture.indices_, covariates, phenotype, fixture.names_, 0.5, true, false};
    reml_optimizer::UnivariateOptions constraint_options;
    constraint_options.method_ = 0;
    constraint_options.max_iterations_ = 1;
    constraint_options.allow_constrained_run_ = true;
    constraint_options.inversion_ = reml_inversion::Policy{0, 0, 0.01};
    const reml_optimizer::UnivariateResult constraint_result =
        reml_optimizer::run_within_family(
            constrained_input, constraint_options, inverse_v, projection, inverse_vx,
            inverse_xt_vx, information, py, constrained_variance);
    if (!check(constraint_result.method_ == 0,
               "within-family constrained run changed the method")) return false;
    if (!expect_close(constrained_variance, constrained, tolerance,
                      "within-family univariate constraint")) return false;
    if (!expect_close(py, constraint_oracle.py_, tolerance,
                      "within-family constrained Py")) return false;
    return expect_double(constraint_result.log_likelihood_, constraint_oracle.log_likelihood_,
                         tolerance, "within-family constrained log likelihood");
}

template <typename Scalar>
bool run_all() {
    return test_convergence_relative_threshold<Scalar>() &&
           test_convergence_likelihood_thresholds<Scalar>() &&
           test_convergence_requires_both_conditions<Scalar>() &&
           test_fixed_variance_driver<Scalar>() &&
           test_em_warm_up_driver<Scalar>() &&
           test_prior_one_step_ai_driver<Scalar>() &&
           test_converged_em_driver<Scalar>() &&
           test_bivariate_fixed_variance_driver<Scalar>() &&
           test_bivariate_fixed_correlation_driver<Scalar>() &&
           test_bivariate_no_constraint_keeps_correlation<Scalar>() &&
           test_within_family_fixed_variance_driver<Scalar>();
}

} // namespace

int main() {
    bool passed = true;
    if (!test_restricted_log_likelihood()) {
        std::cerr << "restricted log likelihood checks failed" << std::endl;
        passed = false;
    }
    if (!test_nonnegative_likelihood_ratio()) {
        std::cerr << "likelihood ratio checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<float>()) {
        std::cerr << "float optimizer checks failed" << std::endl;
        passed = false;
    }
    if (!run_all<double>()) {
        std::cerr << "double optimizer checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
