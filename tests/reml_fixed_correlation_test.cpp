#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLFixedCorrelation.h"
#include "analysis/reml/REMLInversion.h"
#include "analysis/reml/REMLOptimizer.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <algorithm>
#include <cmath>
#include <cstddef>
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

bool expect_components_close(const std::vector<Eigen::MatrixXd>& actual,
                             const std::vector<Eigen::MatrixXd>& expected,
                             double tolerance, const char* label) {
    if (actual.size() != expected.size()) {
        std::cerr << label << ": component count mismatch" << std::endl;
        return false;
    }
    for (size_t i = 0; i < actual.size(); i++) {
        if (!expect_close(actual[i], expected[i], tolerance, label)) return false;
    }
    return true;
}

bool expect_components_exact(const std::vector<Eigen::MatrixXd>& actual,
                             const std::vector<Eigen::MatrixXd>& expected,
                             const char* label) {
    if (actual.size() != expected.size()) {
        std::cerr << label << ": component count mismatch" << std::endl;
        return false;
    }
    for (size_t i = 0; i < actual.size(); i++) {
        if (!expect_exact(actual[i], expected[i], label)) return false;
    }
    return true;
}

// Capture the logger's console stream so the fixed-correlation banner can be
// compared exactly. The stream starts from the default float formatting so the
// banner does not depend on formatting left by an earlier driver call.
class CoutCapture {
  public:
    CoutCapture()
        : saved_(std::cout.rdbuf(stream_.rdbuf())), flags_(std::cout.flags()),
          precision_(std::cout.precision()) {
        std::cout.setf(std::ios::fmtflags(0), std::ios::floatfield);
        std::cout.precision(6);
    }
    ~CoutCapture() {
        std::cout.rdbuf(saved_);
        std::cout.flags(flags_);
        std::cout.precision(precision_);
    }
    std::string str() const {
        return stream_.str();
    }

  private:
    std::ostringstream stream_;
    std::streambuf* saved_;
    std::ios::fmtflags flags_;
    std::streamsize precision_;
};

struct Fixture {
    std::vector<Eigen::MatrixXd> components_;
    std::vector<std::string> names_;
    Eigen::MatrixXd covariates_;
    Eigen::VectorXd phenotype_;
};

Eigen::MatrixXd block_matrix(const Eigen::MatrixXd& trait1,
                             const Eigen::MatrixXd& trait2,
                             const Eigen::MatrixXd& cross) {
    const auto n1 = static_cast<int>(trait1.rows());
    const auto n2 = static_cast<int>(trait2.rows());
    Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(n1 + n2, n1 + n2);
    matrix.topLeftCorner(n1, n1) = trait1;
    matrix.bottomRightCorner(n2, n2) = trait2;
    matrix.bottomLeftCorner(n2, n1) = cross;
    matrix.topRightCorner(n1, n2) = cross.transpose();
    return matrix;
}

// One or two genetic components over three samples per trait. The two
// genetic components reuse independent 3x3 blocks so every updated component
// is visible, and the residual cross block ties the same samples together.
Fixture make_fixture(bool two_genetic_components, const Eigen::VectorXd& phenotype) {
    const Eigen::MatrixXd genetic1_trait1 = (Eigen::MatrixXd(3, 3) << 0.9, 0.2, 0.1,
                                             0.2, 1.1, 0.3,
                                             0.1, 0.3, 1.0)
                                                .finished();
    const Eigen::MatrixXd genetic1_trait2 = (Eigen::MatrixXd(3, 3) << 1.0, 0.1, 0.0,
                                             0.1, 0.8, 0.2,
                                             0.0, 0.2, 1.2)
                                                .finished();
    const Eigen::MatrixXd genetic1_cross = (Eigen::MatrixXd(3, 3) << 0.2, 0.05, 0.0,
                                            0.0, 0.25, 0.05,
                                            0.05, 0.0, 0.3)
                                               .finished();
    const Eigen::MatrixXd genetic2_trait1 = (Eigen::MatrixXd(3, 3) << 1.2, 0.15, 0.05,
                                             0.15, 0.9, 0.1,
                                             0.05, 0.1, 1.1)
                                                .finished();
    const Eigen::MatrixXd genetic2_trait2 = (Eigen::MatrixXd(3, 3) << 0.8, 0.05, 0.1,
                                             0.05, 1.2, 0.0,
                                             0.1, 0.0, 0.9)
                                                .finished();
    const Eigen::MatrixXd genetic2_cross = (Eigen::MatrixXd(3, 3) << 0.1, 0.2, 0.0,
                                            0.05, 0.1, 0.15,
                                            0.2, 0.0, 0.1)
                                               .finished();
    const Eigen::MatrixXd identity = Eigen::MatrixXd::Identity(3, 3);

    Fixture fixture;
    fixture.components_.push_back(block_matrix(genetic1_trait1,
                                               Eigen::MatrixXd::Zero(3, 3), Eigen::MatrixXd::Zero(3, 3)));
    fixture.components_.push_back(block_matrix(Eigen::MatrixXd::Zero(3, 3),
                                               genetic1_trait2, Eigen::MatrixXd::Zero(3, 3)));
    fixture.components_.push_back(block_matrix(Eigen::MatrixXd::Zero(3, 3),
                                               Eigen::MatrixXd::Zero(3, 3), genetic1_cross));
    if (two_genetic_components) {
        fixture.components_.push_back(block_matrix(genetic2_trait1,
                                                   Eigen::MatrixXd::Zero(3, 3), Eigen::MatrixXd::Zero(3, 3)));
        fixture.components_.push_back(block_matrix(Eigen::MatrixXd::Zero(3, 3),
                                                   genetic2_trait2, Eigen::MatrixXd::Zero(3, 3)));
        fixture.components_.push_back(block_matrix(Eigen::MatrixXd::Zero(3, 3),
                                                   Eigen::MatrixXd::Zero(3, 3), genetic2_cross));
    }
    fixture.components_.push_back(block_matrix(identity,
                                               Eigen::MatrixXd::Zero(3, 3), Eigen::MatrixXd::Zero(3, 3)));
    fixture.components_.push_back(block_matrix(Eigen::MatrixXd::Zero(3, 3),
                                               identity, Eigen::MatrixXd::Zero(3, 3)));
    fixture.components_.push_back(block_matrix(Eigen::MatrixXd::Zero(3, 3),
                                               Eigen::MatrixXd::Zero(3, 3), identity));

    if (two_genetic_components) {
        fixture.names_ = {"V(G1)_tr1", "V(G1)_tr2", "C(G1)_tr12",
                          "V(G2)_tr1", "V(G2)_tr2", "C(G2)_tr12",
                          "V(e)_tr1", "V(e)_tr2", "C(e)_tr12"};
    } else {
        fixture.names_ = {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12",
                          "V(e)_tr1", "V(e)_tr2", "C(e)_tr12"};
    }
    fixture.covariates_ = Eigen::MatrixXd::Ones(6, 1);
    fixture.phenotype_ = phenotype;
    return fixture;
}

double trait1_phenotypic_variance(const Eigen::VectorXd& phenotype) {
    const Eigen::VectorXd trait1 = phenotype.head(3);
    const Eigen::VectorXd centered = trait1.array() - trait1.mean();
    return centered.squaredNorm() / (trait1.size() - 1.0);
}

template <typename Scalar>
reml_fixed_correlation::Components<Scalar> cast_components(
    const std::vector<Eigen::MatrixXd>& components) {
    reml_fixed_correlation::Components<Scalar> result(components.size());
    for (size_t i = 0; i < components.size(); i++) {
        result[i] = components[i].template cast<Scalar>().sparseView();
    }
    return result;
}

template <typename Scalar>
std::vector<Eigen::MatrixXd> dense_components(
    const reml_fixed_correlation::Components<Scalar>& components) {
    std::vector<Eigen::MatrixXd> result(components.size());
    for (size_t i = 0; i < components.size(); i++) {
        result[i] = components[i].toDense().template cast<double>();
    }
    return result;
}

// Rebuilds the two trait components of every fixed correlation from the
// original components, exactly as the fixed-correlation update does.
std::vector<Eigen::MatrixXd> update_components(
    const std::vector<Eigen::MatrixXd>& original,
    const bivariate_reml::CorrelationLayout& original_layout,
    const bivariate_reml::CorrelationLayout& reduced_layout,
    const Eigen::VectorXd& variance,
    const std::vector<double>& fixed_values) {
    std::vector<Eigen::MatrixXd> updated(original);
    for (std::size_t i = 0; i < fixed_values.size(); i++) {
        const double g1 = variance[reduced_layout.trait1_[i]];
        const double g2 = variance[reduced_layout.trait2_[i]];
        updated[original_layout.trait1_[i]] = original[original_layout.trait1_[i]] + original[original_layout.covariance_[i]] * (0.5 * fixed_values[i] * std::sqrt(g2 / g1));
        updated[original_layout.trait2_[i]] = original[original_layout.trait2_[i]] + original[original_layout.covariance_[i]] * (0.5 * fixed_values[i] * std::sqrt(g1 / g2));
    }
    return updated;
}

// The 2x2 correlation constraint: bend the eigenvalues that are not
// positive, rescale to the original mean, and rebuild the matrix. Only the
// terminal residual covariance survives in the reduced layout.
void constrain_correlation_oracle(const bivariate_reml::CorrelationLayout& layout,
                                  Eigen::VectorXd& variance, double diagonal_scale) {
    const auto covariance_count = static_cast<int>(layout.covariance_.size());
    const int offset = static_cast<int>(layout.trait1_.size()) - covariance_count;
    for (int c_pos = covariance_count - 1; c_pos >= 0; c_pos--) {
        const int v_pos = c_pos + offset;
        const double variance1 = variance[layout.trait1_[v_pos]];
        const double variance2 = variance[layout.trait2_[v_pos]];
        const double covariance = variance[layout.covariance_[c_pos]];
        const double mean = 0.5 * (variance1 + variance2);
        const double radius =
            std::sqrt(0.25 * (variance1 - variance2) * (variance1 - variance2) + covariance * covariance);
        double small = mean - radius;
        double large = mean + radius;
        if (small > 0.0) continue;

        double sum = 0.0;
        double magnitude = 0.0;
        if (small < 0.0) {
            sum += small;
            magnitude = -small;
        }
        if (large < 0.0) {
            sum += large;
            magnitude = -large;
        }
        const double weight = sum * sum / diagonal_scale + 1.0;
        if (small < 0.0) small = magnitude * (sum - small) * (sum - small) / weight;
        if (large < 0.0) large = magnitude * (sum - large) * (sum - large) / weight;
        const double updated_mean = 0.5 * (small + large);
        small *= mean / updated_mean;
        large *= mean / updated_mean;

        const double angle = 0.5 * std::atan2(2.0 * covariance, variance1 - variance2);
        const double cosine = std::cos(angle);
        const double sine = std::sin(angle);
        variance[layout.trait1_[v_pos]] =
            large * cosine * cosine + small * sine * sine;
        variance[layout.trait2_[v_pos]] =
            large * sine * sine + small * cosine * cosine;
        variance[layout.covariance_[c_pos]] =
            cosine * sine * (large - small);
    }
}

struct OracleResult {
    std::vector<Eigen::MatrixXd> components_;
    Eigen::MatrixXd inverse_v_;
    Eigen::MatrixXd projection_;
    double log_likelihood_ = 0.0;
};

Eigen::MatrixXd build_v(const std::vector<Eigen::MatrixXd>& components,
                        const std::vector<int>& indices,
                        const Eigen::VectorXd& variance) {
    const auto sample_count = static_cast<int>(components[0].rows());
    Eigen::MatrixXd covariance_matrix = Eigen::MatrixXd::Zero(sample_count, sample_count);
    for (std::size_t i = 0; i < indices.size(); i++) {
        covariance_matrix += variance[i] * components[indices[i]];
    }
    return covariance_matrix;
}

void evaluate_state(const Eigen::MatrixXd& covariance_matrix, const Eigen::MatrixXd& covariates,
                    const Eigen::VectorXd& phenotype, OracleResult& result) {
    result.inverse_v_ = covariance_matrix.inverse();
    const double logdet_v = covariance_matrix.ldlt().vectorD().array().log().sum();
    const Eigen::MatrixXd inverse_vx = result.inverse_v_ * covariates;
    const Eigen::MatrixXd xt_vi_x = covariates.transpose() * inverse_vx;
    const Eigen::MatrixXd inverse_xt_vx = xt_vi_x.inverse();
    const double logdet_x = xt_vi_x.ldlt().vectorD().array().log().sum();
    result.projection_ = result.inverse_v_ - inverse_vx * inverse_xt_vx * inverse_vx.transpose();
    const Eigen::VectorXd py = result.projection_ * phenotype;
    result.log_likelihood_ = -0.5 * (logdet_x + logdet_v + (phenotype.transpose() * py)(0, 0));
}

// One or more EM iterations from the reduced initial variance. Components are
// rebuilt from the original sparse components before every covarianceMatrix build.
OracleResult simulate(const Fixture& fixture,
                      const bivariate_reml::CorrelationLayout& original_layout,
                      const bivariate_reml::CorrelationLayout& reduced_layout,
                      const std::vector<int>& reduced_indices,
                      const std::vector<double>& fixed_values,
                      const Eigen::VectorXd& initial_variance, int iterations,
                      bool correlation_constraint, double diagonal_scale) {
    const auto sample_count = static_cast<int>(fixture.phenotype_.size());
    Eigen::VectorXd variance = initial_variance;
    std::vector<Eigen::MatrixXd> working = fixture.components_;
    OracleResult result;

    for (int iteration = 0; iteration < iterations; iteration++) {
        working = update_components(fixture.components_, original_layout,
                                    reduced_layout, variance, fixed_values);
        const Eigen::MatrixXd covariance_matrix = build_v(working, reduced_indices, variance);
        evaluate_state(covariance_matrix, fixture.covariates_, fixture.phenotype_, result);

        Eigen::VectorXd updated(variance.size());
        for (std::size_t i = 0; i < reduced_indices.size(); i++) {
            const Eigen::MatrixXd& component = working[reduced_indices[i]];
            const double trace = (result.projection_ * component).trace();
            const double score =
                (result.projection_ * fixture.phenotype_).dot(component * (result.projection_ * fixture.phenotype_));
            updated[i] = variance[i] - variance[i] * variance[i] * (trace - score) / sample_count;
        }
        variance = updated;
        if (correlation_constraint) {
            constrain_correlation_oracle(reduced_layout, variance, diagonal_scale);
        }
    }
    result.components_ = working;
    return result;
}

Eigen::VectorXd absolute_or_tenth(const Eigen::VectorXd& previous,
                                  const std::vector<int>& indices) {
    Eigen::VectorXd variance(indices.size());
    for (std::size_t i = 0; i < indices.size(); i++) {
        variance[i] = std::fabs(previous[indices[i]]);
        if (variance[i] < 1.0e-30) variance[i] = 0.1;
    }
    return variance;
}

template <typename Scalar>
bool test_single_genetic_component() {
    const Eigen::VectorXd phenotype = (Eigen::VectorXd(6) << 0.8, -1.1, 0.4, 1.6, -0.3, 0.9).finished();
    const Fixture fixture = make_fixture(false, phenotype);
    const bivariate_reml::CorrelationLayout original_layout{{0, 3}, {1, 4}, {2, 5}};
    const bivariate_reml::CorrelationLayout reduced_layout{{0, 2}, {1, 3}, {4}};
    const std::vector<int> component_indices = {0, 1, 2, 3, 4, 5};
    const std::vector<int> reduced_indices = {0, 1, 3, 4, 5};
    const Eigen::VectorXd previous_variance = (Eigen::VectorXd(6) << 0.6, -0.5, 0.15, -0.4, 1.0e-40, 0.05).finished();
    std::vector<double> fixed_values = {0.5};
    const Eigen::VectorXd initial_variance =
        absolute_or_tenth(previous_variance, reduced_indices);
    const double tolerance = tolerance_for<Scalar>();

    const OracleResult oracle = simulate(
        fixture, original_layout, reduced_layout, reduced_indices, fixed_values,
        initial_variance, 1, false, 0.01);

    // covarianceMatrix must be built after the fixed-correlation components are rewritten;
    // using the original components changes the likelihood.
    OracleResult stale_components_oracle;
    evaluate_state(build_v(fixture.components_, reduced_indices, initial_variance),
                   fixture.covariates_, fixture.phenotype_, stale_components_oracle);
    if (!check(std::fabs(stale_components_oracle.log_likelihood_ - oracle.log_likelihood_) > 1e-6,
               "fixture cannot distinguish the updated components")) {
        return false;
    }

    // A raw signed value and a raw below-threshold value both change covarianceMatrix; the
    // fixed-correlation start must use the absolute value and 0.1 instead.
    Eigen::VectorXd raw_sign = initial_variance;
    raw_sign[2] = previous_variance[3];
    const OracleResult raw_sign_oracle = simulate(
        fixture, original_layout, reduced_layout, reduced_indices, fixed_values,
        raw_sign, 1, false, 0.01);
    Eigen::VectorXd raw_tiny = initial_variance;
    raw_tiny[3] = previous_variance[4];
    const OracleResult raw_tiny_oracle = simulate(
        fixture, original_layout, reduced_layout, reduced_indices, fixed_values,
        raw_tiny, 1, false, 0.01);
    if (!check(std::fabs(raw_sign_oracle.log_likelihood_ - oracle.log_likelihood_) > 1e-6,
               "fixture cannot distinguish the absolute initial variance")) {
        return false;
    }
    if (!check(std::fabs(raw_tiny_oracle.log_likelihood_ - oracle.log_likelihood_) > 1e-6,
               "fixture cannot distinguish the 0.1 initial variance")) {
        return false;
    }

    reml_fixed_correlation::Components<Scalar> components =
        cast_components<Scalar>(fixture.components_);
    reml_fixed_correlation::Components<Scalar> original_components = components;
    const std::vector<Eigen::MatrixXd> original_snapshot =
        dense_components(components);
    const reml_fixed_correlation::Vector<Scalar> previous =
        previous_variance.template cast<Scalar>();
    const reml_fixed_correlation::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_fixed_correlation::Vector<Scalar> phenotypes =
        phenotype.template cast<Scalar>();
    reml_fixed_correlation::Matrix<Scalar> inverse_v;
    reml_fixed_correlation::Matrix<Scalar> projection;
    int v_inverse_method = 0;

    reml_optimizer::UnivariateOptions options;
    options.method_ = 0;
    options.max_iterations_ = 1;
    options.allow_constrained_run_ = true;
    options.information_not_invertible_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    const reml_fixed_correlation::Input<Scalar> input{
        fixed_values, original_layout, component_indices, previous, components,
        original_components, covariates, phenotypes, fixture.names_,
        trait1_phenotypic_variance(phenotype), true, false, true, v_inverse_method};
    reml_fixed_correlation::Result result;
    std::string console;
    {
        CoutCapture capture;
        result = reml_fixed_correlation::evaluate(input, options, inverse_v, projection);
        console = capture.str();
    }

    const std::string heading =
        "\nCalculating the logLikelihood for the model with the genetic "
        "correlation being fixed at 0.5\n";
    if (!check(console.compare(0, heading.size(), heading) == 0,
               "singular fixed-correlation banner differs")) {
        std::cerr << "  console began with: " << console << std::endl;
        return false;
    }
    if (!check(fixed_values.size() == 1 && fixed_values[0] == 0.5,
               "single fixed correlation changed")) return false;
    if (!check(result.method_ == 2,
               "one-iteration fixed correlation did not leave the EM warm-up")) {
        return false;
    }
    if (!check(v_inverse_method == 0,
               "single fixed correlation changed the V inversion method")) {
        return false;
    }
    if (!check(result.information_not_invertible_,
               "fixed correlation cleared the inherited information state")) {
        return false;
    }
    if (!expect_close(inverse_v, oracle.inverse_v_, tolerance,
                      "single fixed-correlation inverse V")) return false;
    if (!expect_close(projection, oracle.projection_, tolerance,
                      "single fixed-correlation projection")) return false;
    if (!expect_double(result.log_likelihood_, oracle.log_likelihood_, tolerance,
                       "single fixed-correlation log likelihood")) return false;
    if (!expect_components_close(dense_components(components), oracle.components_,
                                 tolerance,
                                 "single fixed-correlation updated components")) {
        return false;
    }
    if (!expect_components_exact(dense_components(original_components), original_snapshot,
                                 "single fixed-correlation changed the saved components")) {
        return false;
    }

    // A second identical call rebuilds from the saved components instead of
    // adding another fixed-correlation update on top of the first.
    reml_fixed_correlation::Components<Scalar> accumulated = components;
    reml_fixed_correlation::Matrix<Scalar> second_inverse_v;
    reml_fixed_correlation::Matrix<Scalar> second_projection;
    int second_inverse_method = 0;
    const reml_fixed_correlation::Input<Scalar> second_input{
        fixed_values, original_layout, component_indices, previous, accumulated,
        original_components, covariates, phenotypes, fixture.names_,
        trait1_phenotypic_variance(phenotype), true, false, true,
        second_inverse_method};
    reml_fixed_correlation::Result second_result;
    {
        CoutCapture capture;
        second_result = reml_fixed_correlation::evaluate(
            second_input, options, second_inverse_v, second_projection);
    }
    if (!expect_double(second_result.log_likelihood_, result.log_likelihood_, tolerance,
                       "second fixed-correlation call changed the likelihood")) {
        return false;
    }
    if (!expect_close(second_inverse_v, oracle.inverse_v_, tolerance,
                      "second fixed-correlation call accumulated inverse V")) {
        return false;
    }
    if (!expect_close(second_projection, oracle.projection_, tolerance,
                      "second fixed-correlation call accumulated projection")) {
        return false;
    }
    if (!expect_components_close(dense_components(accumulated), oracle.components_,
                                 tolerance,
                                 "second fixed-correlation call accumulated components")) {
        return false;
    }
    return expect_components_exact(dense_components(original_components),
                                   original_snapshot,
                                   "second fixed-correlation call changed the saved components");
}

template <typename Scalar>
bool test_two_genetic_components_truncate() {
    const Eigen::VectorXd phenotype = (Eigen::VectorXd(6) << 0.8, -1.1, 0.4, 1.6, -0.3, 0.9).finished();
    const Fixture fixture = make_fixture(true, phenotype);
    const bivariate_reml::CorrelationLayout original_layout{{0, 3, 6}, {1, 4, 7}, {2, 5, 8}};
    const bivariate_reml::CorrelationLayout reduced_layout{{0, 2, 4}, {1, 3, 5}, {6}};
    const std::vector<int> component_indices = {0, 1, 2, 3, 4, 5, 6, 7, 8};
    const std::vector<int> reduced_indices = {0, 1, 3, 4, 6, 7, 8};
    const Eigen::VectorXd previous_variance = (Eigen::VectorXd(9) << 0.9, -0.7, 0.2, 0.5, 0.6, -0.15, 2.0e-40, 0.35, 0.04).finished();
    std::vector<double> fixed_values = {0.5, -0.4, 0.9};
    const Eigen::VectorXd initial_variance =
        absolute_or_tenth(previous_variance, reduced_indices);
    const double tolerance = tolerance_for<Scalar>();

    const std::vector<double> retained_values(fixed_values.begin(),
                                              fixed_values.begin() + 2);
    const OracleResult oracle = simulate(
        fixture, original_layout, reduced_layout, reduced_indices, retained_values,
        initial_variance, 1, false, 0.01);
    const OracleResult first_only = simulate(
        fixture, original_layout, reduced_layout, reduced_indices,
        std::vector<double>(1, fixed_values[0]), initial_variance, 1, false, 0.01);
    if (!check(std::fabs(first_only.log_likelihood_ - oracle.log_likelihood_) > 1e-6,
               "fixture cannot distinguish the second fixed correlation")) {
        return false;
    }
    Eigen::VectorXd raw_tiny = initial_variance;
    raw_tiny[4] = previous_variance[6];
    const OracleResult raw_tiny_oracle = simulate(
        fixture, original_layout, reduced_layout, reduced_indices, retained_values,
        raw_tiny, 1, false, 0.01);
    if (!check(std::fabs(raw_tiny_oracle.log_likelihood_ - oracle.log_likelihood_) > 1e-6,
               "fixture cannot distinguish the two-component 0.1 start")) {
        return false;
    }

    reml_fixed_correlation::Components<Scalar> components =
        cast_components<Scalar>(fixture.components_);
    reml_fixed_correlation::Components<Scalar> original_components = components;
    const std::vector<Eigen::MatrixXd> original_snapshot =
        dense_components(components);
    const reml_fixed_correlation::Vector<Scalar> previous =
        previous_variance.template cast<Scalar>();
    const reml_fixed_correlation::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_fixed_correlation::Vector<Scalar> phenotypes =
        phenotype.template cast<Scalar>();
    reml_fixed_correlation::Matrix<Scalar> inverse_v;
    reml_fixed_correlation::Matrix<Scalar> projection;
    int v_inverse_method = 0;

    reml_optimizer::UnivariateOptions options;
    options.method_ = 1;
    options.max_iterations_ = 1;
    options.allow_constrained_run_ = true;
    options.information_not_invertible_ = false;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    const reml_fixed_correlation::Input<Scalar> input{
        fixed_values, original_layout, component_indices, previous, components,
        original_components, covariates, phenotypes, fixture.names_,
        trait1_phenotypic_variance(phenotype), true, false, true, v_inverse_method};
    reml_fixed_correlation::Result result;
    std::string console;
    {
        CoutCapture capture;
        result = reml_fixed_correlation::evaluate(input, options, inverse_v, projection);
        console = capture.str();
    }

    const std::string heading =
        "\nCalculating the logLikelihood for the model with the genetic "
        "correlations being fixed at 0.5\t-0.4\n";
    if (!check(console.compare(0, heading.size(), heading) == 0,
               "plural fixed-correlation banner differs or kept extra values")) {
        std::cerr << "  console began with: " << console << std::endl;
        return false;
    }
    if (!check(fixed_values.size() == 2 && fixed_values[0] == 0.5 && fixed_values[1] == -0.4,
               "caller-visible fixed correlations were not truncated")) {
        return false;
    }
    if (!check(result.method_ == 2,
               "two-component fixed correlation did not leave the EM warm-up")) {
        return false;
    }
    if (!check(v_inverse_method == 0,
               "two-component fixed correlation changed the V inversion method")) {
        return false;
    }
    if (!check(!result.information_not_invertible_,
               "two-component fixed correlation invented an information failure")) {
        return false;
    }
    if (!expect_close(inverse_v, oracle.inverse_v_, tolerance,
                      "two-component fixed-correlation inverse V")) return false;
    if (!expect_close(projection, oracle.projection_, tolerance,
                      "two-component fixed-correlation projection")) return false;
    if (!expect_double(result.log_likelihood_, oracle.log_likelihood_, tolerance,
                       "two-component fixed-correlation log likelihood")) return false;
    if (!expect_components_close(dense_components(components), oracle.components_,
                                 tolerance,
                                 "two-component updated components")) return false;
    return expect_components_exact(dense_components(original_components),
                                   original_snapshot,
                                   "two-component fixed correlation changed the saved components");
}

template <typename Scalar>
bool test_correlation_constraint_with_no_constraint() {
    const Eigen::VectorXd phenotype = (Eigen::VectorXd(6) << 0.5106, 1.5066, -1.0004, 0.4120, 1.9531, 0.5376).finished();
    const Fixture fixture = make_fixture(false, phenotype);
    const bivariate_reml::CorrelationLayout original_layout{{0, 3}, {1, 4}, {2, 5}};
    const bivariate_reml::CorrelationLayout reduced_layout{{0, 2}, {1, 3}, {4}};
    const std::vector<int> component_indices = {0, 1, 2, 3, 4, 5};
    const std::vector<int> reduced_indices = {0, 1, 3, 4, 5};
    const Eigen::VectorXd previous_variance = (Eigen::VectorXd(6) << 1.2556, 0.5180, -0.1189, 0.2197, 0.0746, 0.1198).finished();
    std::vector<double> fixed_values = {0.5};
    const Eigen::VectorXd initial_variance =
        absolute_or_tenth(previous_variance, reduced_indices);
    const double tolerance = tolerance_for<Scalar>();

    const OracleResult constrained = simulate(
        fixture, original_layout, reduced_layout, reduced_indices, fixed_values,
        initial_variance, 2, true, 0.01);
    const OracleResult unconstrained = simulate(
        fixture, original_layout, reduced_layout, reduced_indices, fixed_values,
        initial_variance, 2, false, 0.01);
    if (!check(std::fabs(constrained.log_likelihood_ - unconstrained.log_likelihood_) > 1e-3,
               "fixture correlation constraint does not change the likelihood")) {
        return false;
    }

    reml_fixed_correlation::Components<Scalar> components =
        cast_components<Scalar>(fixture.components_);
    reml_fixed_correlation::Components<Scalar> original_components = components;
    const std::vector<Eigen::MatrixXd> original_snapshot =
        dense_components(components);
    const reml_fixed_correlation::Vector<Scalar> previous =
        previous_variance.template cast<Scalar>();
    const reml_fixed_correlation::Matrix<Scalar> covariates =
        fixture.covariates_.template cast<Scalar>();
    const reml_fixed_correlation::Vector<Scalar> phenotypes =
        phenotype.template cast<Scalar>();
    reml_fixed_correlation::Matrix<Scalar> inverse_v;
    reml_fixed_correlation::Matrix<Scalar> projection;
    int v_inverse_method = 0;

    reml_optimizer::UnivariateOptions options;
    options.method_ = 2;
    options.max_iterations_ = 2;
    options.force_converge_ = true;
    options.allow_constrained_run_ = true;
    options.inversion_ = reml_inversion::Policy{0, 0, 0.01};

    const reml_fixed_correlation::Input<Scalar> input{
        fixed_values, original_layout, component_indices, previous, components,
        original_components, covariates, phenotypes, fixture.names_,
        trait1_phenotypic_variance(phenotype), true, false, false, v_inverse_method};
    reml_fixed_correlation::Result result;
    {
        CoutCapture capture;
        result = reml_fixed_correlation::evaluate(input, options, inverse_v, projection);
    }

    if (!check(result.method_ == 2,
               "constrained fixed correlation did not keep the EM method")) {
        return false;
    }
    if (!check(v_inverse_method == 0,
               "constrained fixed correlation changed the V inversion method")) {
        return false;
    }
    if (!check(!result.information_not_invertible_,
               "constrained fixed correlation invented an information failure")) {
        return false;
    }
    if (!expect_close(inverse_v, constrained.inverse_v_, tolerance,
                      "noConstraint did not preserve the correlation constraint")) {
        return false;
    }
    if (!expect_close(projection, constrained.projection_, tolerance,
                      "noConstraint projection skipped the correlation constraint")) {
        return false;
    }
    if (!expect_double(result.log_likelihood_, constrained.log_likelihood_, tolerance,
                       "noConstraint likelihood skipped the correlation constraint")) {
        return false;
    }
    if (!expect_components_close(dense_components(components), constrained.components_,
                                 tolerance,
                                 "noConstraint did not rebuild the constrained components")) {
        return false;
    }
    if (!check(std::fabs(result.log_likelihood_ - unconstrained.log_likelihood_) > 1e-3,
               "fixed-correlation result could not distinguish the constraints")) {
        return false;
    }
    return expect_components_exact(dense_components(original_components),
                                   original_snapshot,
                                   "constrained fixed correlation changed the saved components");
}

} // namespace

int main() {
    bool success = true;
    success = test_single_genetic_component<float>() && success;
    success = test_single_genetic_component<double>() && success;
    success = test_two_genetic_components_truncate<float>() && success;
    success = test_two_genetic_components_truncate<double>() && success;
    success = test_correlation_constraint_with_no_constraint<float>() && success;
    success = test_correlation_constraint_with_no_constraint<double>() && success;
    if (!success) {
        std::cerr << "analysis.reml_fixed_correlation failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_fixed_correlation passed" << std::endl;
    return 0;
}
