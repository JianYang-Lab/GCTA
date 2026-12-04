#include "analysis/reml/REMLInversion.h"
#include "analysis/reml/REMLOptimizer.h"
#include "analysis/reml/REMLReducedModel.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <iostream>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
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
double tolerance_for() {
    return std::is_same<Scalar, double>::value ? 1e-8 : 1e-4;
}

// Capture the logger's console stream so the reduced-model banner can be
// compared exactly.
class CoutCapture {
  public:
    CoutCapture() : saved_(std::cout.rdbuf(stream_.rdbuf())) {
    }
    ~CoutCapture() {
        std::cout.rdbuf(saved_);
    }
    std::string str() const {
        return stream_.str();
    }

  private:
    std::ostringstream stream_;
    std::streambuf* saved_;
};

struct Fixture {
    std::vector<Eigen::MatrixXd> components_;
    std::vector<int> full_indices_;
    std::vector<int> reduced_indices_;
    std::vector<std::string> names_;
    Eigen::MatrixXd covariates_;
    Eigen::VectorXd phenotype_;
};

// Seven stored components with two unused decoys; the full and reduced index
// lists are both non-contiguous so every lookup by component index is visible.
Fixture make_fixture() {
    const int sample_count = 5;
    Fixture fixture;
    fixture.components_.resize(7);
    fixture.components_[0] = 0.5 * Eigen::MatrixXd::Identity(sample_count, sample_count);
    fixture.components_[1] = (Eigen::MatrixXd(sample_count, sample_count) << 1.0, 0.2, 0.1, 0.0, 0.0,
                              0.2, 1.1, 0.3, 0.1, 0.0,
                              0.1, 0.3, 0.9, 0.2, 0.1,
                              0.0, 0.1, 0.2, 1.2, 0.2,
                              0.0, 0.0, 0.1, 0.2, 1.0)
                                 .finished();
    fixture.components_[2] = 0.25 * Eigen::MatrixXd::Identity(sample_count, sample_count);
    fixture.components_[3] = (Eigen::MatrixXd(sample_count, sample_count) << 1.3, 0.1, 0.0, 0.2, 0.05,
                              0.1, 0.8, 0.2, 0.0, 0.1,
                              0.0, 0.2, 1.4, 0.1, 0.0,
                              0.2, 0.0, 0.1, 0.7, 0.1,
                              0.05, 0.1, 0.0, 0.1, 1.2)
                                 .finished();
    fixture.components_[4] = (Eigen::MatrixXd(sample_count, sample_count) << 0.9, 0.05, 0.0, 0.0, 0.0,
                              0.05, 1.0, 0.05, 0.0, 0.0,
                              0.0, 0.05, 0.9, 0.05, 0.0,
                              0.0, 0.0, 0.05, 1.1, 0.05,
                              0.0, 0.0, 0.0, 0.05, 1.0)
                                 .finished();
    fixture.components_[5] = 0.75 * Eigen::MatrixXd::Identity(sample_count, sample_count);
    fixture.components_[6] = (Eigen::MatrixXd(sample_count, sample_count) << 1.1, 0.05, 0.0, 0.0, 0.0,
                              0.05, 1.0, 0.05, 0.0, 0.0,
                              0.0, 0.05, 1.2, 0.05, 0.0,
                              0.0, 0.0, 0.05, 1.0, 0.05,
                              0.0, 0.0, 0.0, 0.05, 1.3)
                                 .finished();
    fixture.full_indices_ = {1, 3, 4, 6};
    fixture.reduced_indices_ = {3, 6};
    fixture.names_ = {"decoy0", "V(G1)", "decoy2", "V(G2)", "V(G3)", "decoy5",
                      "V(e)"};
    fixture.covariates_ = Eigen::MatrixXd::Ones(sample_count, 1);
    fixture.phenotype_ = (Eigen::VectorXd(sample_count) << 0.8, -1.1, 0.4, 1.6, -0.3).finished();
    return fixture;
}

double phenotypic_variance(const Eigen::VectorXd& phenotype) {
    const Eigen::VectorXd centered = phenotype.array() - phenotype.mean();
    return centered.squaredNorm() / (phenotype.size() - 1.0);
}

struct Oracle {
    Eigen::VectorXd variance_;
    Eigen::MatrixXd inverse_v_;
    Eigen::MatrixXd inverse_vx_;
    Eigen::MatrixXd inverse_xt_vx_;
    Eigen::MatrixXd projection_;
    Eigen::VectorXd py_;
    double log_likelihood_ = 0.0;
};

// Independent restatement of the equal-variance start, covarianceMatrix, its inverse and log
// determinant, P and its determinant, Py, and the restricted log likelihood.
Oracle build_oracle(const Fixture& fixture, const std::vector<int>& indices,
                    double phenotypic_variance_value) {
    const auto sample_count = static_cast<int>(fixture.phenotype_.size());
    const auto component_count = static_cast<int>(indices.size());
    Oracle oracle;
    oracle.variance_ =
        Eigen::VectorXd::Constant(component_count,
                                  phenotypic_variance_value / component_count);

    Eigen::MatrixXd covariance_matrix = Eigen::MatrixXd::Zero(sample_count, sample_count);
    for (int i = 0; i < component_count; i++) {
        covariance_matrix += oracle.variance_[i] * fixture.components_[indices[i]];
    }
    oracle.inverse_v_ = covariance_matrix.inverse();
    const double logdet_v = covariance_matrix.ldlt().vectorD().array().log().sum();
    oracle.inverse_vx_ = oracle.inverse_v_ * fixture.covariates_;
    const Eigen::MatrixXd xt_vi_x =
        fixture.covariates_.transpose() * oracle.inverse_vx_;
    const double logdet_x = xt_vi_x.ldlt().vectorD().array().log().sum();
    oracle.inverse_xt_vx_ = xt_vi_x.inverse();
    oracle.projection_ = oracle.inverse_v_ - oracle.inverse_vx_ * oracle.inverse_xt_vx_ * oracle.inverse_vx_.transpose();
    oracle.py_ = oracle.projection_ * fixture.phenotype_;
    oracle.log_likelihood_ = -0.5 * (logdet_x + logdet_v + (fixture.phenotype_.transpose() * oracle.py_)(0, 0));
    return oracle;
}

// One EM step from the initial state, used to show that the fixed-variance
// run leaves the externally visible state at the initial variance.
Eigen::VectorXd expectation_maximization_update(const Fixture& fixture,
                                                const std::vector<int>& indices,
                                                const Oracle& initial) {
    const auto sample_count = static_cast<int>(fixture.phenotype_.size());
    Eigen::VectorXd updated = initial.variance_;
    for (std::size_t i = 0; i < indices.size(); i++) {
        const Eigen::MatrixXd& component = fixture.components_[indices[i]];
        const double trace = (initial.projection_ * component).trace();
        const double score =
            (initial.py_.transpose() * component * initial.py_)(0, 0);
        updated[i] -= initial.variance_[i] * initial.variance_[i] * (trace - score) / sample_count;
    }
    return updated;
}

Oracle build_oracle(const Fixture& fixture, const std::vector<int>& indices,
                    const Eigen::VectorXd& variance) {
    const auto sample_count = static_cast<int>(fixture.phenotype_.size());
    const auto component_count = static_cast<int>(indices.size());
    Oracle oracle;
    oracle.variance_ = variance;

    Eigen::MatrixXd covariance_matrix = Eigen::MatrixXd::Zero(sample_count, sample_count);
    for (int i = 0; i < component_count; i++) {
        covariance_matrix += oracle.variance_[i] * fixture.components_[indices[i]];
    }
    oracle.inverse_v_ = covariance_matrix.inverse();
    const double logdet_v = covariance_matrix.ldlt().vectorD().array().log().sum();
    oracle.inverse_vx_ = oracle.inverse_v_ * fixture.covariates_;
    const Eigen::MatrixXd xt_vi_x =
        fixture.covariates_.transpose() * oracle.inverse_vx_;
    const double logdet_x = xt_vi_x.ldlt().vectorD().array().log().sum();
    oracle.inverse_xt_vx_ = xt_vi_x.inverse();
    oracle.projection_ = oracle.inverse_v_ - oracle.inverse_vx_ * oracle.inverse_xt_vx_ * oracle.inverse_vx_.transpose();
    oracle.py_ = oracle.projection_ * fixture.phenotype_;
    oracle.log_likelihood_ = -0.5 * (logdet_x + logdet_v + (fixture.phenotype_.transpose() * oracle.py_)(0, 0));
    return oracle;
}

template <typename Scalar>
std::vector<reml_reduced_model::Matrix<Scalar>> cast_components(
    const std::vector<Eigen::MatrixXd>& components) {
    std::vector<reml_reduced_model::Matrix<Scalar>> result(components.size());
    for (size_t i = 0; i < components.size(); i++) {
        result[i] = components[i].template cast<Scalar>();
    }
    return result;
}

template <typename Scalar>
bool test_single_component_early_return() {
    const Fixture fixture = make_fixture();
    const std::vector<reml_reduced_model::Matrix<Scalar>> components =
        cast_components<Scalar>(fixture.components_);
    const reml_reduced_model::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_reduced_model::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();

    reml_reduced_model::Matrix<Scalar> inverse_v(2, 2);
    reml_reduced_model::Matrix<Scalar> projection(2, 2);
    inverse_v << static_cast<Scalar>(7.5), static_cast<Scalar>(-3.25),
        static_cast<Scalar>(0.5), static_cast<Scalar>(11.0);
    projection << static_cast<Scalar>(-2.0), static_cast<Scalar>(4.5),
        static_cast<Scalar>(1.25), static_cast<Scalar>(-0.75);
    const reml_reduced_model::Matrix<Scalar> inverse_v_sentinel = inverse_v;
    const reml_reduced_model::Matrix<Scalar> projection_sentinel = projection;

    reml_optimizer::UnivariateOptions options;
    options.method_ = 1;
    options.max_iterations_ = 7;
    options.fixed_variance_ = true;
    options.information_not_invertible_ = true;

    const std::vector<int> full = {6};
    const std::vector<int> reduced = {6};
    const reml_reduced_model::Input<Scalar> input{
        components, full, reduced, covariates, phenotype, fixture.names_,
        phenotypic_variance(fixture.phenotype_), false};
    const reml_reduced_model::Result result =
        reml_reduced_model::evaluate(input, options, inverse_v, projection);

    if (!check(result.log_likelihood_ == 0.0,
               "single-component full model did not return zero")) return false;
    if (!check(result.method_ == 1, "single-component full model changed method")) {
        return false;
    }
    if (!check(result.information_not_invertible_,
               "single-component full model cleared information state")) return false;
    if (!expect_exact(inverse_v, inverse_v_sentinel,
                      "single-component full model touched inverse V")) return false;
    return expect_exact(projection, projection_sentinel,
                        "single-component full model touched projection");
}

template <typename Scalar>
bool test_reduced_one_step_em() {
    const Fixture fixture = make_fixture();
    const double y_ssq = phenotypic_variance(fixture.phenotype_);
    const std::vector<int>& reduced = fixture.reduced_indices_;
    const Oracle oracle = build_oracle(fixture, reduced, y_ssq);
    const double tolerance = tolerance_for<Scalar>();

    const std::vector<int>& full = fixture.full_indices_;
    if (!check(reduced.size() != full.size(),
               "fixture does not distinguish reduced and full counts")) return false;
    const Oracle full_initialization_oracle =
        build_oracle(fixture, reduced, y_ssq / full.size());
    const double scale = std::max(1.0, oracle.inverse_v_.norm());
    if (!check((oracle.inverse_v_ - full_initialization_oracle.inverse_v_).norm() > 1e-3 * scale,
               "fixture cannot distinguish full-list initialization")) return false;

    const std::vector<reml_reduced_model::Matrix<Scalar>> components =
        cast_components<Scalar>(fixture.components_);
    const reml_reduced_model::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_reduced_model::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    reml_reduced_model::Matrix<Scalar> inverse_v;
    reml_reduced_model::Matrix<Scalar> projection;

    reml_optimizer::UnivariateOptions options;
    options.method_ = 0;
    options.max_iterations_ = 1;
    options.allow_constrained_run_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    const reml_reduced_model::Input<Scalar> input{
        components, full, reduced, covariates, phenotype, fixture.names_, y_ssq,
        false};
    reml_reduced_model::Result result;
    std::string console;
    {
        CoutCapture capture;
        result = reml_reduced_model::evaluate(input, options, inverse_v, projection);
        console = capture.str();
    }

    const std::string heading =
        "\nCalculating the logLikelihood for the reduced model ...\n"
        "(variance components 2 5 are dropped from the model)\n";
    if (!check(console.compare(0, heading.size(), heading) == 0,
               "plural reduced-model banner differs")) {
        std::cerr << "  console began with: " << console << std::endl;
        return false;
    }

    if (!check(result.method_ == 2, "one-step reduced model did not leave method 2")) {
        return false;
    }
    if (!check(!result.information_not_invertible_,
               "one-step reduced model unexpectedly flagged information failure")) {
        return false;
    }
    if (!expect_close(inverse_v, oracle.inverse_v_, tolerance,
                      "one-step reduced inverse V")) return false;
    if (!expect_close(projection, oracle.projection_, tolerance,
                      "one-step reduced projection")) return false;
    return expect_double(result.log_likelihood_, oracle.log_likelihood_, tolerance,
                         "one-step reduced log likelihood");
}

template <typename Scalar>
bool test_fixed_variance_inheritance() {
    const Fixture fixture = make_fixture();
    const double y_ssq = phenotypic_variance(fixture.phenotype_);
    const std::vector<int> reduced = {1, 3, 6};
    const Oracle oracle = build_oracle(fixture, reduced, y_ssq);
    const double tolerance = tolerance_for<Scalar>();

    const Eigen::VectorXd updated_variance =
        expectation_maximization_update(fixture, reduced, oracle);
    const Oracle updated_oracle =
        build_oracle(fixture, reduced, updated_variance);
    if (!check(std::fabs(updated_oracle.log_likelihood_ - oracle.log_likelihood_) > 1e-6,
               "fixture EM step does not move the likelihood")) return false;

    const std::vector<reml_reduced_model::Matrix<Scalar>> components =
        cast_components<Scalar>(fixture.components_);
    const reml_reduced_model::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_reduced_model::Vector<Scalar> phenotype =
        fixture.phenotype_.template cast<Scalar>();
    reml_reduced_model::Matrix<Scalar> inverse_v;
    reml_reduced_model::Matrix<Scalar> projection;

    reml_optimizer::UnivariateOptions options;
    options.method_ = 1;
    options.max_iterations_ = 1;
    options.fixed_variance_ = true;
    options.allow_constrained_run_ = true;
    options.information_not_invertible_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    const reml_reduced_model::Input<Scalar> input{
        components, fixture.full_indices_, reduced, covariates, phenotype,
        fixture.names_, y_ssq, true};
    reml_reduced_model::Result result;
    std::string console;
    {
        CoutCapture capture;
        result = reml_reduced_model::evaluate(input, options, inverse_v, projection);
        console = capture.str();
    }

    const std::string heading =
        "\nCalculating the logLikelihood for the reduced model ...\n"
        "(variance component 5 is dropped from the model)\n";
    if (!check(console.compare(0, heading.size(), heading) == 0,
               "singular reduced-model banner differs")) {
        std::cerr << "  console began with: " << console << std::endl;
        return false;
    }

    if (!check(result.method_ == 2,
               "fixed-variance reduced model did not leave method 2")) return false;
    if (!check(result.information_not_invertible_,
               "fixed-variance reduced model lost inherited information state")) {
        return false;
    }
    if (!expect_close(inverse_v, oracle.inverse_v_, tolerance,
                      "fixed-variance reduced inverse V")) return false;
    if (!expect_close(projection, oracle.projection_, tolerance,
                      "fixed-variance reduced projection")) return false;
    if (!expect_double(result.log_likelihood_, oracle.log_likelihood_, tolerance,
                       "fixed-variance reduced log likelihood")) return false;
    if (!check(std::fabs(result.log_likelihood_ - updated_oracle.log_likelihood_) > 1e-6,
               "fixed-variance reduced likelihood matches the EM-updated state")) {
        return false;
    }
    return true;
}

} // namespace

int main() {
    bool success = true;
    success = test_single_component_early_return<float>() && success;
    success = test_single_component_early_return<double>() && success;
    success = test_reduced_one_step_em<float>() && success;
    success = test_reduced_one_step_em<double>() && success;
    success = test_fixed_variance_inheritance<float>() && success;
    success = test_fixed_variance_inheritance<double>() && success;
    if (!success) {
        std::cerr << "analysis.reml_reduced_model failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_reduced_model passed" << std::endl;
    return 0;
}
