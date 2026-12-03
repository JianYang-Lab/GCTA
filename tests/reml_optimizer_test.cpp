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
using Vector = REMLOptimizer::Vector<Scalar>;

template <typename Scalar>
Vector<Scalar> makeVector(std::initializer_list<double> values) {
    Vector<Scalar> result(static_cast<int>(values.size()));
    int index = 0;
    for (double value : values) result[index++] = static_cast<Scalar>(value);
    return result;
}

// Independent restatement of the relative squared norm, used to establish the
// threshold fixture values without calling the module under test.
template <typename Scalar>
Scalar relativeSquaredNorm(const Vector<Scalar>& current, const Vector<Scalar>& previous) {
    auto squaredDifference = static_cast<Scalar>(0);
    auto squaredCurrent = static_cast<Scalar>(0);
    const int numComponents = static_cast<int>(current.size());
    for (int i = 0; i < numComponents; i++) {
        const Scalar difference = current[i] - previous[i];
        squaredDifference += difference * difference;
        squaredCurrent += current[i] * current[i];
    }
    return squaredDifference / squaredCurrent;
}

template <typename Scalar>
bool expectConverged(const Vector<Scalar>& current, const Vector<Scalar>& previous,
                     double dlogL, bool expected, const char* label) {
    const bool actual = REMLOptimizer::hasConverged(current, previous, dlogL);
    if (actual == expected) return true;
    std::cerr << label << ": expected " << (expected ? "true" : "false")
              << " but got " << (actual ? "true" : "false") << " for dlogL=" << dlogL
              << std::endl;
    return false;
}

struct LikelihoodCase {
    double logdetCovariates;
    double logdetVariance;
    double projectedPhenotype;
    double expected;
    const char* label;
};

bool testRestrictedLogLikelihood() {
    // Each expected value is the hand-computed restricted log likelihood
    // -0.5 * (logdetCovariates + logdetVariance + projectedPhenotype).
    const LikelihoodCase cases[] = {
        {1.5, 2.25, -4.0, 0.125, "direct known value"},
        {-3.5, 0.75, 2.25, 0.25, "negative logdetCovariates"},
        {1e16, -1e16, 1.0, -0.5, "left-to-right addition order"},
    };
    for (const LikelihoodCase& testCase : cases) {
        const double actual = REMLOptimizer::restrictedLogLikelihood(
            testCase.logdetCovariates, testCase.logdetVariance,
            testCase.projectedPhenotype);
        if (!check(actual == testCase.expected, testCase.label)) {
            std::cerr << "  inputs: " << testCase.logdetCovariates << ", "
                      << testCase.logdetVariance << ", "
                      << testCase.projectedPhenotype << "; actual " << actual
                      << ", expected " << testCase.expected << std::endl;
            return false;
        }
    }
    return true;
}

bool testNonnegativeLikelihoodRatio() {
    double ratio = REMLOptimizer::nonnegativeLikelihoodRatio(-100.0, -102.5);
    if (!check(ratio == 5.0, "positive likelihood ratio differs")) return false;

    // Reversing the subtraction would give -5 and clamp to zero here.
    ratio = REMLOptimizer::nonnegativeLikelihoodRatio(-100.0, -95.0);
    if (!check(ratio == 0.0 && !std::signbit(ratio), "negative likelihood ratio was not clamped")) {
        return false;
    }

    ratio = REMLOptimizer::nonnegativeLikelihoodRatio(-100.0, -100.0);
    if (!check(ratio == 0.0 && !std::signbit(ratio), "equal likelihoods did not give positive zero")) {
        return false;
    }

    // An exact signed-zero difference is not negative, so it must survive the
    // clamp as negative zero rather than being replaced by +0.
    ratio = REMLOptimizer::nonnegativeLikelihoodRatio(-0.0, 0.0);
    if (!check(ratio == 0.0 && std::signbit(ratio), "signed-zero likelihood ratio was not preserved")) {
        return false;
    }
    return true;
}

template <typename Scalar>
bool testConvergenceRelativeThreshold() {
    const Vector<Scalar> current = makeVector<Scalar>({0.0, 1.0});
    const Vector<Scalar> equal = makeVector<Scalar>({1e-4, 1.0});
    const Vector<Scalar> below = makeVector<Scalar>(
        {static_cast<double>(std::nextafter(static_cast<Scalar>(1e-4),
                                            static_cast<Scalar>(0))),
         1.0});
    const Vector<Scalar> above = makeVector<Scalar>(
        {static_cast<double>(std::nextafter(
             static_cast<Scalar>(1e-4), std::numeric_limits<Scalar>::infinity())),
         1.0});

    const Scalar equalRatio = relativeSquaredNorm(current, equal);
    if constexpr (std::is_same<Scalar, double>::value) {
        // The difference is exactly 1e-4 and the current norm is 1, so the
        // manual relative squared norm is exactly 1e-8.
        if (!check(equalRatio == 1e-8, "double relative norm is not exactly 1e-8")) return false;
    } else {
        // float(1e-4)^2 is below the double threshold; exact equality is only
        // representable in the double case.
        if (!check(static_cast<double>(equalRatio) < 1e-8,
                   "float relative norm is not below 1e-8")) return false;
    }
    if (!check(relativeSquaredNorm(current, below) < 1e-8,
               "relative norm just below 1e-8 is not below threshold")) return false;
    if (!check(relativeSquaredNorm(current, above) > 1e-8,
               "relative norm just above 1e-8 is not above threshold")) return false;

    if constexpr (std::is_same<Scalar, double>::value) {
        if (!expectConverged(current, equal, 0.0, false,
                             "relative norm equal to 1e-8 must not converge")) return false;
    } else {
        if (!expectConverged(current, equal, 0.0, true,
                             "float relative norm below 1e-8 must converge")) return false;
    }
    if (!expectConverged(current, below, 0.0, true,
                         "relative norm below 1e-8 must converge")) return false;
    if (!expectConverged(current, above, 0.0, false,
                         "relative norm above 1e-8 must not converge")) return false;
    return true;
}

template <typename Scalar>
bool testConvergenceLikelihoodThresholds() {
    const Vector<Scalar> current = makeVector<Scalar>({0.25, -0.5, 0.75});
    const Vector<Scalar> previous = current;
    if (!check(relativeSquaredNorm(current, previous) == static_cast<Scalar>(0),
               "stable fixture has a nonzero relative norm")) return false;

    const double below1e4 = std::nextafter(1e-4, 0.0);
    const double above1e4 = std::nextafter(1e-4, std::numeric_limits<double>::infinity());
    const double below1e2 = std::nextafter(1e-2, 0.0);
    const double above1e2 = std::nextafter(1e-2, std::numeric_limits<double>::infinity());

    if (!expectConverged(current, previous, 0.0, true,
                         "zero log-likelihood change must converge")) return false;
    if (!expectConverged(current, previous, below1e4, true,
                         "positive dlogL just below 1e-4 must converge")) return false;
    if (!expectConverged(current, previous, 1e-4, false,
                         "positive dlogL equal to 1e-4 must not converge")) return false;
    if (!expectConverged(current, previous, above1e4, false,
                         "positive dlogL just above 1e-4 must not converge")) return false;
    if (!expectConverged(current, previous, -below1e4, true,
                         "negative dlogL just below 1e-4 must converge")) return false;
    if (!expectConverged(current, previous, -1e-4, true,
                         "negative dlogL equal to 1e-4 must converge")) return false;
    if (!expectConverged(current, previous, -above1e4, true,
                         "negative dlogL just above 1e-4 must converge")) return false;

    if (!expectConverged(current, previous, 1e-3, false,
                         "positive intermediate dlogL must not converge")) return false;
    if (!expectConverged(current, previous, -1e-3, true,
                         "negative intermediate dlogL must converge")) return false;

    if (!expectConverged(current, previous, below1e2, false,
                         "positive dlogL just below 1e-2 must not converge")) return false;
    if (!expectConverged(current, previous, -below1e2, true,
                         "negative dlogL just below 1e-2 must converge")) return false;
    if (!expectConverged(current, previous, 1e-2, false,
                         "positive dlogL equal to 1e-2 must not converge")) return false;
    if (!expectConverged(current, previous, -1e-2, false,
                         "negative dlogL equal to 1e-2 must not converge")) return false;
    if (!expectConverged(current, previous, above1e2, false,
                         "positive dlogL just above 1e-2 must not converge")) return false;
    if (!expectConverged(current, previous, -above1e2, false,
                         "negative dlogL just above 1e-2 must not converge")) return false;
    return true;
}

template <typename Scalar>
bool testConvergenceRequiresBothConditions() {
    const Vector<Scalar> current = makeVector<Scalar>({0.0, 1.0});
    const Vector<Scalar> moved = makeVector<Scalar>(
        {static_cast<double>(std::nextafter(
             static_cast<Scalar>(1e-4), std::numeric_limits<Scalar>::infinity())),
         1.0});
    const Vector<Scalar> stable = current;

    if (!check(relativeSquaredNorm(current, moved) > 1e-8,
               "moved fixture is not above the relative threshold")) return false;
    if (!expectConverged(current, moved, 0.0, false,
                         "relative change above 1e-8 must prevent convergence")) return false;
    if (!expectConverged(current, moved, -1e-3, false,
                         "relative change above 1e-8 must prevent convergence despite dlogL")) {
        return false;
    }
    if (!expectConverged(current, stable, 1e-3, false,
                         "likelihood change above 1e-4 must prevent convergence")) return false;
    return true;
}

struct DriverFixture {
    std::vector<Eigen::MatrixXd> components;
    std::vector<int> indices;
    std::vector<std::string> names;
    Eigen::MatrixXd covariates;
    Eigen::VectorXd phenotype;
};

DriverFixture twoComponentFixture() {
    DriverFixture fixture;
    fixture.components.resize(3);
    fixture.components[0] = (Eigen::MatrixXd(4, 4) << 1.0, 0.2, 0.1, 0.0,
                             0.2, 1.1, 0.3, 0.1,
                             0.1, 0.3, 0.9, 0.2,
                             0.0, 0.1, 0.2, 1.2)
                                .finished();
    // Deliberately unused: the component indices skip this position.
    fixture.components[1] = 0.5 * Eigen::MatrixXd::Identity(4, 4);
    fixture.components[2] = (Eigen::MatrixXd(4, 4) << 1.3, 0.1, 0.0, 0.2,
                             0.1, 0.8, 0.2, 0.0,
                             0.0, 0.2, 1.4, 0.1,
                             0.2, 0.0, 0.1, 0.7)
                                .finished();
    fixture.indices = {0, 2};
    fixture.names = {"V(G1)", "unused", "V(G2)"};
    fixture.covariates = Eigen::MatrixXd::Ones(4, 1);
    fixture.phenotype = (Eigen::VectorXd(4) << 1.2, -0.4, 0.7, 2.1).finished();
    return fixture;
}

DriverFixture fiveComponentFixture() {
    DriverFixture fixture;
    fixture.components.resize(5);
    fixture.components[0] = 0.4 * Eigen::MatrixXd::Identity(5, 5);
    fixture.components[1] = (Eigen::MatrixXd(5, 5) << 1.0, 0.15, 0.05, 0.0, 0.1,
                             0.15, 1.2, 0.2, 0.05, 0.0,
                             0.05, 0.2, 0.9, 0.1, 0.05,
                             0.0, 0.05, 0.1, 1.1, 0.15,
                             0.1, 0.0, 0.05, 0.15, 1.0)
                                .finished();
    fixture.components[2] = 0.6 * Eigen::MatrixXd::Identity(5, 5);
    fixture.components[3] = (Eigen::MatrixXd(5, 5) << 1.3, 0.1, 0.0, 0.2, 0.05,
                             0.1, 0.8, 0.2, 0.0, 0.1,
                             0.0, 0.2, 1.4, 0.1, 0.0,
                             0.2, 0.0, 0.1, 0.7, 0.1,
                             0.05, 0.1, 0.0, 0.1, 1.2)
                                .finished();
    fixture.components[4] = 0.75 * Eigen::MatrixXd::Identity(5, 5);
    fixture.indices = {1, 3};
    fixture.names = {"unused0", "V(G1)", "unused2", "V(G2)", "unused4"};
    fixture.covariates = Eigen::MatrixXd::Ones(5, 1);
    fixture.phenotype = (Eigen::VectorXd(5) << 0.8, -1.1, 0.4, 1.6, -0.3).finished();
    return fixture;
}

DriverFixture singleComponentFixture() {
    DriverFixture fixture;
    fixture.components.resize(1);
    fixture.components[0] = Eigen::MatrixXd::Identity(3, 3);
    fixture.indices = {0};
    fixture.names = {"V(e)"};
    fixture.covariates = Eigen::MatrixXd::Ones(3, 1);
    fixture.phenotype = (Eigen::VectorXd(3) << 1.0, -1.0, 0.0).finished();
    return fixture;
}

struct DriverOracle {
    Eigen::MatrixXd inverseV;
    Eigen::MatrixXd inverseVX;
    Eigen::MatrixXd inverseXtVX;
    Eigen::MatrixXd projection;
    Eigen::MatrixXd Py;
    Eigen::MatrixXd aiInformation;
    Eigen::MatrixXd fisherInformation;
    Eigen::VectorXd traces;
    Eigen::VectorXd scores;
    double logLikelihood = 0.0;
};

// Independent restatement of covarianceMatrix, its inverse and log determinant, P and its
// determinants, Py, and the AI/Fisher matrices from their definitions.
DriverOracle buildOracle(const DriverFixture& fixture, const Eigen::VectorXd& variance) {
    const auto sampleCount = static_cast<int>(fixture.covariates.rows());
    const auto componentCount = static_cast<int>(fixture.indices.size());
    DriverOracle oracle;

    Eigen::MatrixXd covarianceMatrix = Eigen::MatrixXd::Zero(sampleCount, sampleCount);
    for (int i = 0; i < componentCount; i++) {
        covarianceMatrix += variance[i] * fixture.components[fixture.indices[i]];
    }
    oracle.inverseV = covarianceMatrix.inverse();
    const double logdetV = covarianceMatrix.ldlt().vectorD().array().log().sum();
    oracle.inverseVX = oracle.inverseV * fixture.covariates;
    const Eigen::MatrixXd XtViX = fixture.covariates.transpose() * oracle.inverseVX;
    const double logdetX = std::log(XtViX(0, 0));
    // The legacy slot named Xt_Vi_X_i holds its inverse after calcu_P.
    oracle.inverseXtVX = XtViX.inverse();
    oracle.projection = oracle.inverseV - oracle.inverseVX * oracle.inverseXtVX * oracle.inverseVX.transpose();
    oracle.Py = oracle.projection * fixture.phenotype;
    oracle.logLikelihood = -0.5 * (logdetX + logdetV + (fixture.phenotype.transpose() * oracle.Py)(0, 0));

    Eigen::MatrixXd APy(sampleCount, componentCount);
    oracle.traces.resize(componentCount);
    oracle.scores.resize(componentCount);
    oracle.aiInformation.resize(componentCount, componentCount);
    oracle.fisherInformation.resize(componentCount, componentCount);
    for (int i = 0; i < componentCount; i++) {
        const Eigen::MatrixXd& component = fixture.components[fixture.indices[i]];
        APy.col(i) = component * oracle.Py;
        oracle.traces(i) = (oracle.projection * component).trace();
        oracle.scores(i) = (oracle.Py.transpose() * component * oracle.Py)(0, 0);
    }
    for (int i = 0; i < componentCount; i++) {
        for (int j = 0; j < componentCount; j++) {
            oracle.aiInformation(i, j) = 0.5 * (APy.col(i).transpose() * oracle.projection * APy.col(j))(0, 0);
            oracle.fisherInformation(i, j) = (oracle.projection * fixture.components[fixture.indices[i]] * oracle.projection * fixture.components[fixture.indices[j]]).trace();
        }
    }
    return oracle;
}

template <typename Scalar>
std::vector<REMLOptimizer::Matrix<Scalar>> castComponents(const DriverFixture& fixture) {
    std::vector<REMLOptimizer::Matrix<Scalar>> components(fixture.components.size());
    for (size_t i = 0; i < fixture.components.size(); i++) {
        components[i] = fixture.components[i].template cast<Scalar>();
    }
    return components;
}

template <typename Scalar>
REMLOptimizer::Vector<Scalar> castVector(const Eigen::VectorXd& values) {
    REMLOptimizer::Vector<Scalar> result(values.size());
    const int numValues = static_cast<int>(values.size());
    for (int i = 0; i < numValues; i++) result[i] = static_cast<Scalar>(values[i]);
    return result;
}

template <typename Actual, typename Expected>
bool expectClose(const Actual& actual, const Expected& expected, double tolerance,
                 const char* label) {
    const Eigen::MatrixXd actualDouble = actual.template cast<double>();
    const Eigen::MatrixXd expectedDouble = expected.template cast<double>();
    if (actualDouble.rows() != expectedDouble.rows() || actualDouble.cols() != expectedDouble.cols()) {
        std::cerr << label << ": shape mismatch" << std::endl;
        return false;
    }
    const double scale = std::max(1.0, expectedDouble.norm());
    const double difference = (actualDouble - expectedDouble).norm();
    if (difference <= tolerance * scale) return true;
    std::cerr << label << ": norm difference " << difference << " exceeds "
              << tolerance * scale << std::endl;
    return false;
}

template <typename Actual, typename Expected>
bool expectExact(const Actual& actual, const Expected& expected, const char* label) {
    const Eigen::MatrixXd actualDouble = actual.template cast<double>();
    const Eigen::MatrixXd expectedDouble = expected.template cast<double>();
    if (actualDouble.rows() != expectedDouble.rows() || actualDouble.cols() != expectedDouble.cols()) {
        std::cerr << label << ": shape mismatch" << std::endl;
        return false;
    }
    if ((actualDouble.array() == expectedDouble.array()).all()) return true;
    std::cerr << label << ": values differ" << std::endl;
    return false;
}

bool expectDouble(double actual, double expected, double tolerance, const char* label) {
    const double scale = std::max(1.0, std::fabs(expected));
    if (std::fabs(actual - expected) <= tolerance * scale) return true;
    std::cerr << label << ": actual " << actual << ", expected " << expected << std::endl;
    return false;
}

template <typename Scalar>
double driverTolerance() {
    return std::is_same<Scalar, double>::value ? 1e-8 : 1e-4;
}

template <typename Scalar>
bool testFixedVarianceDriver() {
    const DriverFixture fixture = twoComponentFixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(2) << 0.55, 0.35).finished();
    const DriverOracle oracle = buildOracle(fixture, initial);
    const double tolerance = driverTolerance<Scalar>();

    const std::vector<REMLOptimizer::Matrix<Scalar>> components =
        castComponents<Scalar>(fixture);
    const REMLOptimizer::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLOptimizer::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    REMLOptimizer::Vector<Scalar> variance = castVector<Scalar>(initial);
    const REMLOptimizer::Vector<Scalar> initialVariance = variance;
    const REMLOptimizer::UnivariateInput<Scalar> input{
        components, fixture.indices, covariates, phenotype, fixture.names, 0.8, true, true};

    REMLOptimizer::UnivariateOptions options;
    options.method = 0;
    options.maxIterations = 1;
    options.fixedVariance = true;
    options.allowConstrainedRun = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    REMLOptimizer::Matrix<Scalar> inverseV;
    REMLOptimizer::Matrix<Scalar> projection;
    REMLOptimizer::Matrix<Scalar> inverseVX;
    REMLOptimizer::Matrix<Scalar> inverseXtVX;
    REMLOptimizer::Matrix<Scalar> information;
    REMLOptimizer::Vector<Scalar> Py;
    const REMLOptimizer::UnivariateResult result = REMLOptimizer::runUnivariate(
        input, options, inverseV, projection, inverseVX, inverseXtVX, information,
        Py, variance);

    if (!expectExact(variance, initialVariance,
                     "fixed variance was not restored exactly")) return false;
    if (!check(result.method == 0, "fixed-variance run changed the method")) return false;
    if (!check(!result.informationNotInvertible,
               "fixed-variance run unexpectedly flagged information failure")) return false;
    if (!expectClose(inverseV, oracle.inverseV, tolerance, "fixed inverse V")) return false;
    if (!expectClose(inverseVX, oracle.inverseVX, tolerance, "fixed Vi_X")) return false;
    if (!expectClose(inverseXtVX, oracle.inverseXtVX, tolerance, "fixed Xt_Vi_X_i")) {
        return false;
    }
    if (!expectClose(projection, oracle.projection, tolerance, "fixed P")) return false;
    if (!expectClose(Py, oracle.Py, tolerance, "fixed Py")) return false;
    if (!expectClose(information, oracle.aiInformation.inverse(), tolerance,
                     "fixed AI information")) return false;
    return expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                        "fixed log likelihood");
}

template <typename Scalar>
bool testEmWarmUpDriver() {
    const DriverFixture fixture = fiveComponentFixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(2) << 0.45, 0.3).finished();
    const DriverOracle oracle = buildOracle(fixture, initial);
    const double tolerance = driverTolerance<Scalar>();

    Eigen::VectorXd expected = initial;
    const int numComponents = static_cast<int>(initial.size());
    for (int i = 0; i < numComponents; i++) {
        expected[i] = initial[i] - initial[i] * initial[i] * (oracle.traces[i] - oracle.scores[i]) / fixture.covariates.rows();
    }

    const std::vector<REMLOptimizer::Matrix<Scalar>> components =
        castComponents<Scalar>(fixture);
    const REMLOptimizer::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLOptimizer::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    REMLOptimizer::Vector<Scalar> variance = castVector<Scalar>(initial);
    const REMLOptimizer::UnivariateInput<Scalar> input{
        components, fixture.indices, covariates, phenotype, fixture.names, 0.8, false, true};

    REMLOptimizer::UnivariateOptions options;
    options.method = 0;
    options.maxIterations = 1;
    options.allowConstrainedRun = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    REMLOptimizer::Matrix<Scalar> inverseV;
    REMLOptimizer::Matrix<Scalar> projection;
    REMLOptimizer::Matrix<Scalar> inverseVX;
    REMLOptimizer::Matrix<Scalar> inverseXtVX;
    REMLOptimizer::Matrix<Scalar> information =
        REMLOptimizer::Matrix<Scalar>::Constant(2, 2, static_cast<Scalar>(123.0));
    const REMLOptimizer::Matrix<Scalar> untouchedInformation = information;
    REMLOptimizer::Vector<Scalar> Py;
    const REMLOptimizer::UnivariateResult result = REMLOptimizer::runUnivariate(
        input, options, inverseV, projection, inverseVX, inverseXtVX, information,
        Py, variance);

    if (!check(result.method == 2, "maxIter=1 EM warm-up did not leave method 2")) {
        return false;
    }
    if (!check(!result.informationNotInvertible,
               "EM warm-up unexpectedly flagged information failure")) return false;
    if (!expectClose(variance, expected, tolerance, "EM warm-up update")) return false;
    if (!expectClose(Py, oracle.Py, tolerance, "EM warm-up Py")) return false;
    if (!expectExact(information, untouchedInformation,
                     "EM warm-up without convergence touched Hi")) return false;
    if (!expectClose(projection, oracle.projection, tolerance, "EM warm-up P")) return false;
    return expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                        "EM warm-up log likelihood");
}

template <typename Scalar>
bool testPriorOneStepAiDriver() {
    const DriverFixture fixture = twoComponentFixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(2) << 0.6, 0.4).finished();
    const DriverOracle oracle = buildOracle(fixture, initial);
    const double tolerance = driverTolerance<Scalar>();

    Eigen::VectorXd scores = oracle.scores;
    const int numComponents = static_cast<int>(scores.size());
    for (int i = 0; i < numComponents; i++) {
        scores[i] = -0.5 * (oracle.traces[i] - scores[i]);
    }
    const Eigen::VectorXd expected = initial + 0.316 * (oracle.aiInformation.inverse() * scores);

    const std::vector<REMLOptimizer::Matrix<Scalar>> components =
        castComponents<Scalar>(fixture);
    const REMLOptimizer::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLOptimizer::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    REMLOptimizer::Vector<Scalar> variance = castVector<Scalar>(initial);
    const REMLOptimizer::UnivariateInput<Scalar> input{
        components, fixture.indices, covariates, phenotype, fixture.names, 0.8, true, true};

    REMLOptimizer::UnivariateOptions options;
    options.method = 0;
    options.maxIterations = 1;
    options.allowConstrainedRun = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    REMLOptimizer::Matrix<Scalar> inverseV;
    REMLOptimizer::Matrix<Scalar> projection;
    REMLOptimizer::Matrix<Scalar> inverseVX;
    REMLOptimizer::Matrix<Scalar> inverseXtVX;
    REMLOptimizer::Matrix<Scalar> information;
    REMLOptimizer::Vector<Scalar> Py;
    const REMLOptimizer::UnivariateResult result = REMLOptimizer::runUnivariate(
        input, options, inverseV, projection, inverseVX, inverseXtVX, information,
        Py, variance);

    if (!check(result.method == 0, "prior one-step AI changed the method")) return false;
    if (!check(!result.informationNotInvertible,
               "prior one-step AI unexpectedly flagged information failure")) return false;
    if (!expectClose(variance, expected, tolerance, "prior one-step AI update")) return false;
    if (!expectClose(Py, oracle.Py, tolerance, "prior one-step AI Py")) return false;
    if (!expectClose(information, oracle.aiInformation.inverse(), tolerance,
                     "prior one-step AI information")) return false;
    return expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                        "prior one-step log likelihood");
}

template <typename Scalar>
bool testConvergedEmDriver() {
    const DriverFixture fixture = singleComponentFixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(1) << 1.0).finished();
    const DriverOracle oracle = buildOracle(fixture, initial);
    const double tolerance = driverTolerance<Scalar>();

    const std::vector<REMLOptimizer::Matrix<Scalar>> components =
        castComponents<Scalar>(fixture);
    const REMLOptimizer::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLOptimizer::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    REMLOptimizer::Vector<Scalar> variance = castVector<Scalar>(initial);
    const REMLOptimizer::UnivariateInput<Scalar> input{
        components, fixture.indices, covariates, phenotype, fixture.names, 0.8, false, true};

    // The fixture is an exact EM fixed point: trace(P A) equals Py' A Py, so
    // the second iteration converges and the final EM path must install
    // 2 * inverse(Fisher information).
    REMLOptimizer::UnivariateOptions options;
    options.method = 2;
    options.maxIterations = 2;
    options.allowConstrainedRun = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    REMLOptimizer::Matrix<Scalar> inverseV;
    REMLOptimizer::Matrix<Scalar> projection;
    REMLOptimizer::Matrix<Scalar> inverseVX;
    REMLOptimizer::Matrix<Scalar> inverseXtVX;
    REMLOptimizer::Matrix<Scalar> information;
    REMLOptimizer::Vector<Scalar> Py;
    const REMLOptimizer::UnivariateResult result = REMLOptimizer::runUnivariate(
        input, options, inverseV, projection, inverseVX, inverseXtVX, information,
        Py, variance);

    if (!check(result.method == 2, "converged EM changed the method")) return false;
    if (!check(!result.informationNotInvertible,
               "converged EM unexpectedly flagged information failure")) return false;
    if (!expectClose(variance, initial, tolerance, "converged EM variance")) return false;
    if (!expectClose(information, 2.0 * oracle.fisherInformation.inverse(), tolerance,
                     "converged EM final information")) return false;
    return expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                        "converged EM log likelihood");
}

template <typename Scalar>
using Sparse = BivariateREML::Sparse<Scalar>;

template <typename Scalar>
using Components = BivariateREML::Components<Scalar>;

// A two-trait fixture with two individuals per trait. Component 6 is an unused
// decoy; the bivariate model selects components 0..5 through componentIndices.
struct BivariateFixture {
    std::vector<Eigen::MatrixXd> components;
    std::vector<int> indices;
    std::vector<int> reducedIndices;
    std::vector<std::string> names;
    Eigen::MatrixXd covariates;
    Eigen::VectorXd phenotype;
    BivariateREML::CorrelationLayout layout;
    BivariateREML::CorrelationLayout reducedLayout;
};

BivariateFixture bivariateFixture() {
    const int perTrait = 6;
    const int sampleCount = 2 * perTrait;
    BivariateFixture fixture;
    fixture.components.assign(7, Eigen::MatrixXd::Zero(sampleCount, sampleCount));
    for (int i = 0; i < perTrait; i++) {
        for (int j = 0; j < perTrait; j++) {
            fixture.components[0](i, j) =
                std::pow(0.35, std::abs(i - j)) + (i == j ? 0.05 : 0.0);
            fixture.components[1](perTrait + i, perTrait + j) =
                std::pow(0.25, std::abs(i - j)) + (i == j ? 0.05 : 0.0);
            const double cross =
                0.2 * ((i + 1) * (j + 2) % 5) / 5.0 + (i == j ? 0.3 : 0.0);
            fixture.components[2](i, perTrait + j) = cross;
            fixture.components[2](perTrait + j, i) = cross;
        }
    }
    fixture.components[3].topLeftCorner(perTrait, perTrait) =
        Eigen::MatrixXd::Identity(perTrait, perTrait);
    fixture.components[4].bottomRightCorner(perTrait, perTrait) =
        Eigen::MatrixXd::Identity(perTrait, perTrait);
    fixture.components[5].topRightCorner(perTrait, perTrait) =
        Eigen::MatrixXd::Identity(perTrait, perTrait);
    fixture.components[5].bottomLeftCorner(perTrait, perTrait) =
        Eigen::MatrixXd::Identity(perTrait, perTrait);
    for (int i = 0; i < sampleCount; i++) {
        fixture.components[6](i, i) = 2.0 + i;
    }
    fixture.indices = {0, 1, 2, 3, 4, 5};
    fixture.reducedIndices = {0, 1, 3, 4, 5};
    fixture.names = {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12",
                     "V(e)_tr1", "V(e)_tr2", "C(e)_tr12"};
    fixture.covariates = Eigen::MatrixXd::Zero(sampleCount, 2);
    fixture.covariates.topLeftCorner(perTrait, 1).setOnes();
    fixture.covariates.bottomRightCorner(perTrait, 1).setOnes();
    fixture.phenotype = (Eigen::VectorXd(12) << 0.5, -0.2, 1.1, 0.3, 0.9, -0.7,
                         0.4, 0.8, -0.3, 1.2, 0.1, -0.6)
                            .finished();
    fixture.layout = BivariateREML::CorrelationLayout{{0, 3}, {1, 4}, {2, 5}};
    fixture.reducedLayout = BivariateREML::CorrelationLayout{{0, 2}, {1, 3}, {4}};
    return fixture;
}

// A within-family fixture with two relatedness components that carry
// off-diagonal entries and an identity residual. Component indices are
// non-contiguous so the sparse order is exercised independently of the
// storage order.
struct WithinFamilyFixture {
    std::vector<Eigen::MatrixXd> components;
    std::vector<int> indices;
    std::vector<std::string> names;
    Eigen::MatrixXd covariates;
    Eigen::VectorXd phenotype;
};

WithinFamilyFixture withinFamilyFixture() {
    WithinFamilyFixture fixture;
    fixture.components.resize(5);
    // Unused decoy at position 0.
    fixture.components[0] = 0.5 * Eigen::MatrixXd::Identity(4, 4);
    fixture.components[1] = (Eigen::MatrixXd(4, 4) << 1.0, 0.2, 0.1, 0.0,
                             0.2, 1.1, 0.3, 0.1,
                             0.1, 0.3, 0.9, 0.2,
                             0.0, 0.1, 0.2, 1.2)
                                .finished();
    // Unused decoy at position 2.
    fixture.components[2] = 0.25 * Eigen::MatrixXd::Identity(4, 4);
    fixture.components[3] = (Eigen::MatrixXd(4, 4) << 1.3, 0.1, 0.0, 0.2,
                             0.1, 0.8, 0.2, 0.0,
                             0.0, 0.2, 1.4, 0.1,
                             0.2, 0.0, 0.1, 0.7)
                                .finished();
    fixture.components[4] = Eigen::MatrixXd::Identity(4, 4);
    fixture.indices = {1, 3, 4};
    fixture.names = {"unused0", "V(G1)", "unused2", "V(G2)", "V(e)"};
    fixture.covariates = Eigen::MatrixXd::Ones(4, 1);
    fixture.phenotype = (Eigen::VectorXd(4) << 1.2, -0.4, 0.7, 2.1).finished();
    return fixture;
}

template <typename Scalar>
Sparse<Scalar> makeSparseComponent(const Eigen::MatrixXd& dense) {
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
Components<Scalar> makeSparseComponents(
    const std::vector<Eigen::MatrixXd>& components) {
    Components<Scalar> result(components.size());
    for (size_t i = 0; i < components.size(); i++) {
        result[i] = makeSparseComponent<Scalar>(components[i]);
    }
    return result;
}

template <typename Scalar>
Eigen::MatrixXd denseSparseComponent(const Sparse<Scalar>& sparse) {
    Eigen::MatrixXd dense = Eigen::MatrixXd::Zero(sparse.rows(), sparse.cols());
    for (int k = 0; k < sparse.outerSize(); k++) {
        for (typename Sparse<Scalar>::InnerIterator it(sparse, k); it; ++it) {
            dense(it.row(), it.col()) = static_cast<double>(it.value());
        }
    }
    return dense;
}

template <typename Scalar>
bool expectSparseClose(const Components<Scalar>& actual,
                       const std::vector<Eigen::MatrixXd>& expected,
                       double tolerance, const char* label) {
    if (actual.size() != expected.size()) {
        std::cerr << label << ": component counts differ" << std::endl;
        return false;
    }
    for (size_t k = 0; k < actual.size(); k++) {
        if (!expectClose(denseSparseComponent(actual[k]), expected[k], tolerance,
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
    Eigen::MatrixXd inverseV;
    Eigen::MatrixXd inverseVX;
    Eigen::MatrixXd inverseXtVX;
    Eigen::MatrixXd projection;
    Eigen::VectorXd Py;
    Eigen::MatrixXd aiInformation;
    Eigen::VectorXd traces;
    Eigen::VectorXd scores;
    double logLikelihood = 0.0;
};

BivariateOracle buildBivariateOracle(const std::vector<Eigen::MatrixXd>& components,
                                     const std::vector<int>& componentIndices,
                                     const Eigen::MatrixXd& covariates,
                                     const Eigen::VectorXd& phenotype,
                                     const Eigen::VectorXd& variance) {
    const auto sampleCount = static_cast<int>(phenotype.size());
    const auto componentCount = static_cast<int>(componentIndices.size());
    BivariateOracle oracle;

    Eigen::MatrixXd covarianceMatrix = Eigen::MatrixXd::Zero(sampleCount, sampleCount);
    for (int i = 0; i < componentCount; i++) {
        covarianceMatrix += variance[i] * components[componentIndices[i]];
    }
    oracle.inverseV = covarianceMatrix.inverse();
    oracle.inverseVX = oracle.inverseV * covariates;
    const Eigen::MatrixXd XtViX = covariates.transpose() * oracle.inverseVX;
    oracle.inverseXtVX = XtViX.inverse();
    oracle.projection = oracle.inverseV - oracle.inverseVX * oracle.inverseXtVX * oracle.inverseVX.transpose();
    oracle.Py = oracle.projection * phenotype;
    oracle.logLikelihood = -0.5 * (std::log(std::fabs(XtViX.determinant())) + std::log(std::fabs(covarianceMatrix.determinant())) + (phenotype.transpose() * oracle.Py)(0, 0));

    Eigen::MatrixXd APy(sampleCount, componentCount);
    oracle.traces.resize(componentCount);
    oracle.scores.resize(componentCount);
    oracle.aiInformation.resize(componentCount, componentCount);
    for (int i = 0; i < componentCount; i++) {
        const Eigen::MatrixXd& component = components[componentIndices[i]];
        APy.col(i) = component * oracle.Py;
        oracle.traces(i) = (oracle.projection * component).trace();
        oracle.scores(i) = (oracle.Py.transpose() * component * oracle.Py)(0, 0);
    }
    for (int i = 0; i < componentCount; i++) {
        for (int j = 0; j < componentCount; j++) {
            oracle.aiInformation(i, j) = 0.5 * (APy.col(i).transpose() * oracle.projection * APy.col(j))(0, 0);
        }
    }
    return oracle;
}

// Independent dense restatement of the within-family driver state at one
// variance vector. The within-family inverse is covarianceMatrix^-1 times the last selected
// component, which is the identity residual in the fixture.
struct WithinFamilyOracle {
    Eigen::MatrixXd inverseV;
    Eigen::MatrixXd inverseVX;
    Eigen::MatrixXd inverseXtVX;
    Eigen::MatrixXd projection;
    Eigen::VectorXd Py;
    Eigen::MatrixXd aiInformation;
    Eigen::VectorXd traces;
    Eigen::VectorXd scores;
    double logLikelihood = 0.0;
};

WithinFamilyOracle buildWithinFamilyOracle(
    const std::vector<Eigen::MatrixXd>& components,
    const std::vector<int>& componentIndices,
    const Eigen::MatrixXd& covariates,
    const Eigen::VectorXd& phenotype,
    const Eigen::VectorXd& variance) {
    const auto sampleCount = static_cast<int>(phenotype.size());
    const auto componentCount = static_cast<int>(componentIndices.size());
    WithinFamilyOracle oracle;

    Eigen::MatrixXd covarianceMatrix = Eigen::MatrixXd::Zero(sampleCount, sampleCount);
    for (int i = 0; i < componentCount; i++) {
        covarianceMatrix += variance[i] * components[componentIndices[i]];
    }
    const Eigen::MatrixXd inverse = covarianceMatrix.inverse();
    oracle.inverseV = inverse * components[componentIndices.back()];
    const double logdetV = covarianceMatrix.ldlt().vectorD().array().log().sum();
    oracle.inverseVX = oracle.inverseV * covariates;
    const Eigen::MatrixXd XtViX = covariates.transpose() * oracle.inverseVX;
    const double logdetX = std::log(XtViX(0, 0));
    oracle.inverseXtVX = XtViX.inverse();
    oracle.projection = oracle.inverseV - oracle.inverseVX * oracle.inverseXtVX * oracle.inverseVX.transpose();
    oracle.Py = oracle.projection * phenotype;
    oracle.logLikelihood = -0.5 * (logdetX + logdetV + (phenotype.transpose() * oracle.Py)(0, 0));

    Eigen::MatrixXd APy(sampleCount, componentCount);
    oracle.traces.resize(componentCount);
    oracle.scores.resize(componentCount);
    oracle.aiInformation.resize(componentCount, componentCount);
    for (int i = 0; i < componentCount; i++) {
        const Eigen::MatrixXd& component = components[componentIndices[i]];
        APy.col(i) = component * oracle.Py;
        oracle.traces(i) = (oracle.projection * component).trace();
        oracle.scores(i) = (oracle.Py.transpose() * component * oracle.Py)(0, 0);
    }
    for (int i = 0; i < componentCount; i++) {
        for (int j = 0; j < componentCount; j++) {
            oracle.aiInformation(i, j) = 0.5 * (APy.col(i).transpose() * oracle.projection * APy.col(j))(0, 0);
        }
    }
    return oracle;
}

// Independent restatement of the fixed-correlation component rebuild from the
// original components and the current reduced-layout variances.
std::vector<Eigen::MatrixXd> fixedCorrelationComponents(
    const std::vector<Eigen::MatrixXd>& originalComponents,
    const BivariateREML::CorrelationLayout& reducedLayout,
    const BivariateREML::CorrelationLayout& originalLayout,
    const std::vector<double>& fixedValues,
    const Eigen::VectorXd& variance) {
    std::vector<Eigen::MatrixXd> updated = originalComponents;
    for (std::size_t i = 0; i < fixedValues.size(); i++) {
        const double g1 = variance[reducedLayout.trait1[i]];
        const double g2 = variance[reducedLayout.trait2[i]];
        const int trait1 = originalLayout.trait1[i];
        const int trait2 = originalLayout.trait2[i];
        const int covariance = originalLayout.covariance[i];
        updated[trait1] = originalComponents[trait1] + originalComponents[covariance] * (0.5 * fixedValues[i] * std::sqrt(g2 / g1));
        updated[trait2] = originalComponents[trait2] + originalComponents[covariance] * (0.5 * fixedValues[i] * std::sqrt(g1 / g2));
    }
    return updated;
}

// Literal legacy bending of one 2x2 variance-covariance matrix, overlapping the
// module only in Eigen's eigensolver.
template <typename Scalar>
Eigen::Matrix<Scalar, 2, 2> constrainedBlock(
    const Eigen::Matrix<Scalar, 2, 2>& block, double diagonalScale) {
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix<Scalar, 2, 2>> eigensolver(block);
    Eigen::Matrix<Scalar, 2, 1> values = eigensolver.eigenvalues();
    if (values.minCoeff() > static_cast<Scalar>(0.0)) return block;

    const double originalMean = values.mean();
    double sum = 0.0;
    double lastNegative = 0.0;
    const int numValues = static_cast<int>(values.size());
    for (int i = 0; i < numValues; i++) {
        if (values[i] >= 0) continue;
        sum += static_cast<double>(values[i]);
        lastNegative = -static_cast<double>(values[i]);
    }
    const double weight = sum * sum / diagonalScale + 1.0;
    for (int i = 0; i < numValues; i++) {
        if (values[i] >= 0) continue;
        values[i] = static_cast<Scalar>(lastNegative * (sum - values[i]) * (sum - values[i]) / weight);
    }
    values *= static_cast<Scalar>(originalMean / values.mean());
    return eigensolver.eigenvectors() * values.asDiagonal() * eigensolver.eigenvectors().transpose();
}

template <typename Scalar>
Eigen::Matrix<Scalar, Eigen::Dynamic, 1> constrainCorrelationOracle(
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> values,
    const BivariateREML::CorrelationLayout& layout,
    bool ignoreResidualCovariance, double diagonalScale) {
    const auto covarianceCount = static_cast<int>(layout.covariance.size());
    int offset = static_cast<int>(layout.trait1.size()) - covarianceCount;
    if (ignoreResidualCovariance) offset--;
    for (int position = covarianceCount - 1; position >= 0; position--) {
        const int variancePosition = position + offset;
        Eigen::Matrix<Scalar, 2, 2> block;
        block(0, 0) = values[layout.trait1[variancePosition]];
        block(1, 1) = values[layout.trait2[variancePosition]];
        block(0, 1) = block(1, 0) = values[layout.covariance[position]];
        const Eigen::Matrix<Scalar, 2, 2> constrained =
            constrainedBlock(block, diagonalScale);
        values[layout.trait1[variancePosition]] = constrained(0, 0);
        values[layout.trait2[variancePosition]] = constrained(1, 1);
        values[layout.covariance[position]] = constrained(0, 1);
    }
    return values;
}

// Literal legacy constrain_varcmp for the bivariate branch. Delta is shared by
// both traits and the marker uses the local loop index.
template <typename Scalar>
Eigen::Matrix<Scalar, Eigen::Dynamic, 1> constrainVarianceOracle(
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> values,
    const std::vector<int>& trait1, const std::vector<int>& trait2,
    double phenotypicVariance) {
    const double floorValue = phenotypicVariance * 1e-6;
    double delta = 0.0;
    int count = 0;
    std::vector<int> constrained(values.size(), 0);
    for (std::size_t i = 0; i < trait1.size(); i++) {
        const int position = trait1[i];
        if (values[position] < static_cast<Scalar>(0.0)) {
            delta += floorValue - static_cast<double>(values[position]);
            values[position] = static_cast<Scalar>(floorValue);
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
            delta += floorValue - static_cast<double>(values[position]);
            values[position] = static_cast<Scalar>(floorValue);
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
bool testBivariateFixedVarianceDriver() {
    const BivariateFixture fixture = bivariateFixture();
    const Eigen::VectorXd initial =
        (Eigen::VectorXd(6) << 0.6, 0.4, 0.1, 0.25, 0.3, 0.08).finished();
    const BivariateOracle oracle = buildBivariateOracle(
        fixture.components, fixture.indices, fixture.covariates,
        fixture.phenotype, initial);
    const double tolerance = driverTolerance<Scalar>();

    Components<Scalar> components =
        makeSparseComponents<Scalar>(fixture.components);
    const REMLOptimizer::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLOptimizer::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    REMLOptimizer::Vector<Scalar> variance = castVector<Scalar>(initial);
    const REMLOptimizer::Vector<Scalar> initialVariance = variance;
    const std::vector<double> fixedValues;
    Components<Scalar> originalComponents;
    BivariateREML::CorrelationLayout layout = fixture.layout;
    int vInverseMethod = 0;
    const REMLOptimizer::BivariateInput<Scalar> input{
        components, fixture.indices, layout, covariates, phenotype,
        fixture.names, 0.5, true, true, false, true, false, layout, fixedValues,
        originalComponents, vInverseMethod};

    REMLOptimizer::UnivariateOptions options;
    options.method = 0;
    options.maxIterations = 1;
    options.fixedVariance = true;
    options.allowConstrainedRun = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    REMLOptimizer::Matrix<Scalar> inverseV;
    REMLOptimizer::Matrix<Scalar> projection;
    REMLOptimizer::Matrix<Scalar> inverseVX;
    REMLOptimizer::Matrix<Scalar> inverseXtVX;
    REMLOptimizer::Matrix<Scalar> information;
    REMLOptimizer::Vector<Scalar> Py;
    const REMLOptimizer::UnivariateResult result = REMLOptimizer::runBivariate(
        input, options, inverseV, projection, inverseVX, inverseXtVX, information,
        Py, variance);

    if (!expectExact(variance, initialVariance,
                     "fixed bivariate variance was not restored exactly")) return false;
    if (!check(result.method == 0, "fixed bivariate run changed the method")) return false;
    if (!check(!result.informationNotInvertible,
               "fixed bivariate run flagged information failure")) return false;
    if (!check(vInverseMethod == 0,
               "fixed bivariate run did not keep the Cholesky method")) return false;
    if (!expectSparseClose(components, fixture.components, tolerance,
                           "fixed bivariate run changed the sparse components")) {
        return false;
    }
    if (!expectClose(inverseV, oracle.inverseV, tolerance, "fixed bivariate inverse V")) {
        return false;
    }
    if (!expectClose(inverseVX, oracle.inverseVX, tolerance, "fixed bivariate Vi_X")) {
        return false;
    }
    if (!expectClose(inverseXtVX, oracle.inverseXtVX, tolerance,
                     "fixed bivariate Xt_Vi_X_i")) return false;
    if (!expectClose(projection, oracle.projection, tolerance, "fixed bivariate P")) {
        return false;
    }
    if (!expectClose(Py, oracle.Py, tolerance, "fixed bivariate Py")) return false;
    if (!expectClose(information, oracle.aiInformation.inverse(), tolerance,
                     "fixed bivariate AI information")) return false;
    return expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                        "fixed bivariate log likelihood");
}

template <typename Scalar>
bool testBivariateFixedCorrelationDriver() {
    const BivariateFixture fixture = bivariateFixture();
    const std::vector<double> fixedValues{0.5};
    const Eigen::VectorXd firstInitial =
        (Eigen::VectorXd(5) << 0.6, 0.4, 0.3, 0.35, 0.1).finished();
    const Eigen::VectorXd secondInitial =
        (Eigen::VectorXd(5) << 0.5, 0.55, 0.28, 0.4, 0.12).finished();
    const double tolerance = driverTolerance<Scalar>();

    const std::vector<Eigen::MatrixXd> firstUpdated = fixedCorrelationComponents(
        fixture.components, fixture.reducedLayout, fixture.layout, fixedValues,
        firstInitial);
    const std::vector<Eigen::MatrixXd> secondUpdated = fixedCorrelationComponents(
        fixture.components, fixture.reducedLayout, fixture.layout, fixedValues,
        secondInitial);
    const BivariateOracle firstOracle = buildBivariateOracle(
        firstUpdated, fixture.reducedIndices, fixture.covariates,
        fixture.phenotype, firstInitial);
    const BivariateOracle secondOracle = buildBivariateOracle(
        secondUpdated, fixture.reducedIndices, fixture.covariates,
        fixture.phenotype, secondInitial);

    Components<Scalar> components =
        makeSparseComponents<Scalar>(fixture.components);
    const Components<Scalar> originalComponents = components;
    const REMLOptimizer::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLOptimizer::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    BivariateREML::CorrelationLayout reducedLayout = fixture.reducedLayout;
    BivariateREML::CorrelationLayout originalLayout = fixture.layout;
    int vInverseMethod = 0;
    const REMLOptimizer::BivariateInput<Scalar> input{
        components, fixture.reducedIndices, reducedLayout, covariates, phenotype,
        fixture.names, 0.5, true, true, false, true, true, originalLayout,
        fixedValues, originalComponents, vInverseMethod};

    REMLOptimizer::UnivariateOptions options;
    options.method = 0;
    options.maxIterations = 1;
    options.allowConstrainedRun = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    REMLOptimizer::Matrix<Scalar> inverseV;
    REMLOptimizer::Matrix<Scalar> projection;
    REMLOptimizer::Matrix<Scalar> inverseVX;
    REMLOptimizer::Matrix<Scalar> inverseXtVX;
    REMLOptimizer::Matrix<Scalar> information;
    REMLOptimizer::Vector<Scalar> Py;
    REMLOptimizer::Vector<Scalar> variance = castVector<Scalar>(firstInitial);
    const REMLOptimizer::UnivariateResult firstResult = REMLOptimizer::runBivariate(
        input, options, inverseV, projection, inverseVX, inverseXtVX, information,
        Py, variance);

    if (!check(firstResult.method == 0,
               "fixed-rG run changed the method")) return false;
    if (!expectSparseClose(components, firstUpdated, tolerance,
                           "fixed-rG components were not updated before V")) {
        return false;
    }
    if (!expectClose(inverseV, firstOracle.inverseV, tolerance,
                     "fixed-rG inverse V")) return false;
    if (!expectClose(inverseVX, firstOracle.inverseVX, tolerance,
                     "fixed-rG Vi_X")) return false;
    if (!expectClose(inverseXtVX, firstOracle.inverseXtVX, tolerance,
                     "fixed-rG Xt_Vi_X_i")) return false;
    if (!expectClose(projection, firstOracle.projection, tolerance,
                     "fixed-rG P")) return false;
    if (!expectClose(Py, firstOracle.Py, tolerance, "fixed-rG Py")) return false;
    if (!expectClose(information, firstOracle.aiInformation.inverse(), tolerance,
                     "fixed-rG AI information")) return false;
    if (!expectDouble(firstResult.logLikelihood, firstOracle.logLikelihood,
                      tolerance, "fixed-rG log likelihood")) return false;

    // The second call starts from the components rebuilt by the first call.
    // Rebuilding from the original components must reproduce the second
    // oracle; accumulating the second increment on the first result must not.
    variance = castVector<Scalar>(secondInitial);
    const REMLOptimizer::UnivariateResult secondResult = REMLOptimizer::runBivariate(
        input, options, inverseV, projection, inverseVX, inverseXtVX, information,
        Py, variance);
    if (!check(secondResult.method == 0,
               "second fixed-rG run changed the method")) return false;
    if (!expectSparseClose(components, secondUpdated, tolerance,
                           "second fixed-rG update accumulated the first")) {
        return false;
    }
    if (!expectClose(inverseV, secondOracle.inverseV, tolerance,
                     "second fixed-rG inverse V")) return false;
    if (!expectDouble(secondResult.logLikelihood, secondOracle.logLikelihood,
                      tolerance, "second fixed-rG log likelihood")) return false;

    std::vector<Eigen::MatrixXd> accumulated = firstUpdated;
    accumulated[fixture.layout.trait1[0]] = firstUpdated[fixture.layout.trait1[0]] + fixture.components[fixture.layout.covariance[0]] * (0.5 * fixedValues[0] * std::sqrt(secondInitial[fixture.reducedLayout.trait2[0]] / secondInitial[fixture.reducedLayout.trait1[0]]));
    const double accumulationDifference =
        (accumulated[fixture.layout.trait1[0]] - secondUpdated[fixture.layout.trait1[0]])
            .norm();
    if (!check(accumulationDifference > tolerance,
               "fixed-rG fixture does not distinguish accumulation")) return false;

    // The orchestration must leave the original components and layout alone.
    if (!expectSparseClose(originalComponents, fixture.components, tolerance,
                           "fixed-rG original components were mutated")) return false;
    return check(originalLayout.trait1 == fixture.layout.trait1 && originalLayout.trait2 == fixture.layout.trait2 && originalLayout.covariance == fixture.layout.covariance,
                 "fixed-rG original layout was mutated");
}

template <typename Scalar>
bool testBivariateNoConstraintKeepsCorrelation() {
    const BivariateFixture fixture = bivariateFixture();
    const Eigen::VectorXd initial =
        (Eigen::VectorXd(6) << 1.40003024, 0.268828396, 1.11819132,
         0.109914976, 0.58271447, 0.889680179)
            .finished();
    const double tolerance = driverTolerance<Scalar>();
    const BivariateOracle oracle = buildBivariateOracle(
        fixture.components, fixture.indices, fixture.covariates,
        fixture.phenotype, initial);

    Eigen::VectorXd unconstrained = initial;
    const int numComponents = static_cast<int>(initial.size());
    for (int i = 0; i < numComponents; i++) {
        unconstrained[i] = initial[i] - initial[i] * initial[i] * (oracle.traces[i] - oracle.scores[i]) / fixture.phenotype.size();
    }
    bool hasNegativeVariance = false;
    for (std::size_t i = 0; i < fixture.layout.trait1.size(); i++) {
        if (unconstrained[fixture.layout.trait1[i]] < 0.0 || unconstrained[fixture.layout.trait2[i]] < 0.0) {
            hasNegativeVariance = true;
        }
    }
    if (!check(hasNegativeVariance,
               "no-constraint fixture has no negative variance component")) {
        return false;
    }

    const REMLOptimizer::Vector<Scalar> unconstrainedScalar =
        castVector<Scalar>(unconstrained);
    const REMLOptimizer::Vector<Scalar> expected = constrainCorrelationOracle(
        unconstrainedScalar, fixture.layout, false, 0.01);
    const REMLOptimizer::Vector<Scalar> varianceConstrained =
        constrainCorrelationOracle(
            constrainVarianceOracle(
                unconstrainedScalar, fixture.layout.trait1,
                fixture.layout.trait2, 0.5),
            fixture.layout, false, 0.01);

    if (!check(static_cast<double>((expected - unconstrainedScalar).norm()) > 1e-6,
               "no-constraint fixture did not exercise the correlation constraint")) {
        return false;
    }
    if (!check(static_cast<double>((expected - varianceConstrained).norm()) > 1e-6,
               "no-constraint fixture cannot distinguish the variance constraint")) {
        return false;
    }

    Components<Scalar> components =
        makeSparseComponents<Scalar>(fixture.components);
    const REMLOptimizer::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLOptimizer::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    REMLOptimizer::Vector<Scalar> variance = castVector<Scalar>(initial);
    BivariateREML::CorrelationLayout layout = fixture.layout;
    const std::vector<double> fixedValues;
    Components<Scalar> originalComponents;
    int vInverseMethod = 0;
    const REMLOptimizer::BivariateInput<Scalar> input{
        components, fixture.indices, layout, covariates, phenotype,
        fixture.names, 0.5, true, true, false, false, false, layout, fixedValues,
        originalComponents, vInverseMethod};

    REMLOptimizer::UnivariateOptions options;
    options.method = 2;
    options.maxIterations = 1;
    options.allowConstrainedRun = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    REMLOptimizer::Matrix<Scalar> inverseV;
    REMLOptimizer::Matrix<Scalar> projection;
    REMLOptimizer::Matrix<Scalar> inverseVX;
    REMLOptimizer::Matrix<Scalar> inverseXtVX;
    REMLOptimizer::Matrix<Scalar> information =
        REMLOptimizer::Matrix<Scalar>::Constant(6, 6, static_cast<Scalar>(123.0));
    const REMLOptimizer::Matrix<Scalar> untouchedInformation = information;
    REMLOptimizer::Vector<Scalar> Py;
    const REMLOptimizer::UnivariateResult result = REMLOptimizer::runBivariate(
        input, options, inverseV, projection, inverseVX, inverseXtVX, information,
        Py, variance);

    if (!check(vInverseMethod == 1,
               "non-PD bivariate run did not switch to the LU method")) return false;
    if (!expectClose(variance, expected, tolerance,
                     "no-constraint run lost the correlation constraint")) return false;
    if (!check(static_cast<double>((variance - varianceConstrained).norm()) > 0.1,
               "no-constraint run applied the variance constraint")) {
        return false;
    }
    if (!expectClose(Py, oracle.Py, tolerance, "no-constraint EM Py")) return false;
    if (!expectExact(information, untouchedInformation,
                     "no-constraint EM touched the information matrix")) return false;
    if (!expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                      "no-constraint EM log likelihood")) return false;

    // Disabling both constraints must reproduce the unconstrained EM update.
    BivariateREML::CorrelationLayout freeLayout = fixture.layout;
    const REMLOptimizer::BivariateInput<Scalar> freeInput{
        components, fixture.indices, freeLayout, covariates, phenotype,
        fixture.names, 0.5, true, true, false, true, false, freeLayout,
        fixedValues, originalComponents, vInverseMethod};
    variance = castVector<Scalar>(initial);
    information = untouchedInformation;
    const REMLOptimizer::UnivariateResult freeResult = REMLOptimizer::runBivariate(
        freeInput, options, inverseV, projection, inverseVX, inverseXtVX,
        information, Py, variance);
    if (!expectClose(variance, unconstrainedScalar, tolerance,
                     "no-constraint run applied a constraint")) return false;
    return expectDouble(freeResult.logLikelihood, oracle.logLikelihood, tolerance,
                        "unconstrained EM log likelihood");
}

// Literal legacy constrain_varcmp for the univariate branch, which is also the
// within-family path.
template <typename Scalar>
Eigen::Matrix<Scalar, Eigen::Dynamic, 1> constrainUnivariateOracle(
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> values, double phenotypicVariance) {
    const double floorValue = phenotypicVariance * 1e-6;
    double delta = 0.0;
    int count = 0;
    std::vector<int> constrained(values.size(), 0);
    const int numValues = static_cast<int>(values.size());
    for (int i = 0; i < numValues; i++) {
        if (values[i] < static_cast<Scalar>(0.0)) {
            delta += floorValue - static_cast<double>(values[i]);
            values[i] = static_cast<Scalar>(floorValue);
            constrained[i] = 1;
            count++;
        }
    }
    delta /= (values.size() - count);
    for (int i = 0; i < numValues; i++) {
        if (constrained[i] < 1 && static_cast<double>(values[i]) > delta) {
            values[i] -= static_cast<Scalar>(delta);
        }
    }
    return values;
}

template <typename Scalar>
bool testWithinFamilyFixedVarianceDriver() {
    const WithinFamilyFixture fixture = withinFamilyFixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(3) << 0.55, 0.35, 0.8).finished();
    const WithinFamilyOracle oracle = buildWithinFamilyOracle(
        fixture.components, fixture.indices, fixture.covariates,
        fixture.phenotype, initial);
    const double tolerance = driverTolerance<Scalar>();

    Components<Scalar> components =
        makeSparseComponents<Scalar>(fixture.components);
    const REMLOptimizer::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLOptimizer::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    REMLOptimizer::Vector<Scalar> variance = castVector<Scalar>(initial);
    const REMLOptimizer::Vector<Scalar> initialVariance = variance;
    // Within-family uses the univariate constraint and has no correlation
    // constraint; noConstraint keeps this fixture free of both.
    const REMLOptimizer::WithinFamilyInput<Scalar> input{
        components, fixture.indices, covariates, phenotype, fixture.names, 0.5, true, true};

    REMLOptimizer::UnivariateOptions options;
    options.method = 0;
    options.maxIterations = 1;
    options.fixedVariance = true;
    options.allowConstrainedRun = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    REMLOptimizer::Matrix<Scalar> inverseV;
    REMLOptimizer::Matrix<Scalar> projection;
    REMLOptimizer::Matrix<Scalar> inverseVX;
    REMLOptimizer::Matrix<Scalar> inverseXtVX;
    REMLOptimizer::Matrix<Scalar> information;
    REMLOptimizer::Vector<Scalar> Py;
    const REMLOptimizer::UnivariateResult result = REMLOptimizer::runWithinFamily(
        input, options, inverseV, projection, inverseVX, inverseXtVX, information,
        Py, variance);

    if (!expectExact(variance, initialVariance,
                     "fixed within-family variance was not restored exactly")) {
        return false;
    }
    if (!check(result.method == 0, "fixed within-family run changed the method")) {
        return false;
    }
    if (!check(!result.informationNotInvertible,
               "fixed within-family run flagged information failure")) return false;
    if (!expectSparseClose(components, fixture.components, tolerance,
                           "fixed within-family run changed the sparse components")) {
        return false;
    }
    if (!expectClose(inverseV, oracle.inverseV, tolerance,
                     "fixed within-family inverse V")) return false;
    if (!expectClose(inverseVX, oracle.inverseVX, tolerance,
                     "fixed within-family Vi_X")) return false;
    if (!expectClose(inverseXtVX, oracle.inverseXtVX, tolerance,
                     "fixed within-family Xt_Vi_X_i")) return false;
    if (!expectClose(projection, oracle.projection, tolerance,
                     "fixed within-family P")) return false;
    if (!expectClose(Py, oracle.Py, tolerance, "fixed within-family Py")) return false;
    if (!expectClose(information, oracle.aiInformation.inverse(), tolerance,
                     "fixed within-family AI information")) return false;
    if (!expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                      "fixed within-family log likelihood")) return false;

    // The within-family driver must use the univariate variance constraint and
    // never a bivariate correlation constraint. A one-iteration AI run whose
    // update drives the second component negative exercises that path; the
    // fixture has no correlation layout at all.
    const Eigen::VectorXd constraintInitial =
        (Eigen::VectorXd(3) << 0.001, 0.001, 0.1).finished();
    const WithinFamilyOracle constraintOracle = buildWithinFamilyOracle(
        fixture.components, fixture.indices, fixture.covariates,
        fixture.phenotype, constraintInitial);
    const Eigen::VectorXd constraintScores =
        -0.5 * (constraintOracle.traces - constraintOracle.scores);
    const Eigen::VectorXd unconstrained = constraintInitial + 0.316 * (constraintOracle.aiInformation.inverse() * constraintScores);
    if (!check(unconstrained.minCoeff() < 0.0,
               "within-family constraint fixture has no negative update")) {
        return false;
    }
    const REMLOptimizer::Vector<Scalar> unconstrainedScalar =
        castVector<Scalar>(unconstrained);
    const REMLOptimizer::Vector<Scalar> constrained =
        constrainUnivariateOracle(unconstrainedScalar, 0.5);
    if (!check(static_cast<double>((unconstrainedScalar - constrained).norm()) > 1e-6,
               "within-family constraint fixture cannot distinguish the constraint")) {
        return false;
    }

    REMLOptimizer::Vector<Scalar> constrainedVariance =
        castVector<Scalar>(constraintInitial);
    const REMLOptimizer::WithinFamilyInput<Scalar> constrainedInput{
        components, fixture.indices, covariates, phenotype, fixture.names, 0.5, true, false};
    REMLOptimizer::UnivariateOptions constraintOptions;
    constraintOptions.method = 0;
    constraintOptions.maxIterations = 1;
    constraintOptions.allowConstrainedRun = true;
    constraintOptions.inversion = REMLInversion::Policy{0, 0, 0.01};
    const REMLOptimizer::UnivariateResult constraintResult =
        REMLOptimizer::runWithinFamily(
            constrainedInput, constraintOptions, inverseV, projection, inverseVX,
            inverseXtVX, information, Py, constrainedVariance);
    if (!check(constraintResult.method == 0,
               "within-family constrained run changed the method")) return false;
    if (!expectClose(constrainedVariance, constrained, tolerance,
                     "within-family univariate constraint")) return false;
    if (!expectClose(Py, constraintOracle.Py, tolerance,
                     "within-family constrained Py")) return false;
    return expectDouble(constraintResult.logLikelihood, constraintOracle.logLikelihood,
                        tolerance, "within-family constrained log likelihood");
}

template <typename Scalar>
bool runAll() {
    return testConvergenceRelativeThreshold<Scalar>() &&
           testConvergenceLikelihoodThresholds<Scalar>() &&
           testConvergenceRequiresBothConditions<Scalar>() &&
           testFixedVarianceDriver<Scalar>() &&
           testEmWarmUpDriver<Scalar>() &&
           testPriorOneStepAiDriver<Scalar>() &&
           testConvergedEmDriver<Scalar>() &&
           testBivariateFixedVarianceDriver<Scalar>() &&
           testBivariateFixedCorrelationDriver<Scalar>() &&
           testBivariateNoConstraintKeepsCorrelation<Scalar>() &&
           testWithinFamilyFixedVarianceDriver<Scalar>();
}

} // namespace

int main() {
    bool passed = true;
    if (!testRestrictedLogLikelihood()) {
        std::cerr << "restricted log likelihood checks failed" << std::endl;
        passed = false;
    }
    if (!testNonnegativeLikelihoodRatio()) {
        std::cerr << "likelihood ratio checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<float>()) {
        std::cerr << "float optimizer checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<double>()) {
        std::cerr << "double optimizer checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
