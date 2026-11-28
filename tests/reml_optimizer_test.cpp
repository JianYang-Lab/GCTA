#include "analysis/REMLOptimizer.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

namespace {

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template<typename Scalar>
using Vector = REMLOptimizer::Vector<Scalar>;

template<typename Scalar>
Vector<Scalar> makeVector(std::initializer_list<double> values) {
    Vector<Scalar> result(static_cast<int>(values.size()));
    int index = 0;
    for(double value : values) result[index++] = static_cast<Scalar>(value);
    return result;
}

// Independent restatement of the relative squared norm, used to establish the
// threshold fixture values without calling the module under test.
template<typename Scalar>
Scalar relativeSquaredNorm(const Vector<Scalar> &current, const Vector<Scalar> &previous) {
    Scalar squaredDifference = static_cast<Scalar>(0);
    Scalar squaredCurrent = static_cast<Scalar>(0);
    for(int i = 0; i < current.size(); i++) {
        const Scalar difference = current[i] - previous[i];
        squaredDifference += difference * difference;
        squaredCurrent += current[i] * current[i];
    }
    return squaredDifference / squaredCurrent;
}

template<typename Scalar>
bool expectConverged(const Vector<Scalar> &current, const Vector<Scalar> &previous,
                     double dlogL, bool expected, const char *label) {
    const bool actual = REMLOptimizer::hasConverged(current, previous, dlogL);
    if(actual == expected) return true;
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
    const char *label;
};

bool testRestrictedLogLikelihood() {
    // Each expected value is the hand-computed restricted log likelihood
    // -0.5 * (logdetCovariates + logdetVariance + projectedPhenotype).
    const LikelihoodCase cases[] = {
        {1.5, 2.25, -4.0, 0.125, "direct known value"},
        {-3.5, 0.75, 2.25, 0.25, "negative logdetCovariates"},
        {1e16, -1e16, 1.0, -0.5, "left-to-right addition order"},
    };
    for(const LikelihoodCase &testCase : cases) {
        const double actual = REMLOptimizer::restrictedLogLikelihood(
            testCase.logdetCovariates, testCase.logdetVariance,
            testCase.projectedPhenotype);
        if(!check(actual == testCase.expected, testCase.label)) {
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
    if(!check(ratio == 5.0, "positive likelihood ratio differs")) return false;

    // Reversing the subtraction would give -5 and clamp to zero here.
    ratio = REMLOptimizer::nonnegativeLikelihoodRatio(-100.0, -95.0);
    if(!check(ratio == 0.0 && !std::signbit(ratio), "negative likelihood ratio was not clamped")) {
        return false;
    }

    ratio = REMLOptimizer::nonnegativeLikelihoodRatio(-100.0, -100.0);
    if(!check(ratio == 0.0 && !std::signbit(ratio), "equal likelihoods did not give positive zero")) {
        return false;
    }

    // An exact signed-zero difference is not negative, so it must survive the
    // clamp as negative zero rather than being replaced by +0.
    ratio = REMLOptimizer::nonnegativeLikelihoodRatio(-0.0, 0.0);
    if(!check(ratio == 0.0 && std::signbit(ratio), "signed-zero likelihood ratio was not preserved")) {
        return false;
    }
    return true;
}

template<typename Scalar>
bool testConvergenceRelativeThreshold() {
    const Vector<Scalar> current = makeVector<Scalar>({0.0, 1.0});
    const Vector<Scalar> equal = makeVector<Scalar>({1e-4, 1.0});
    const Vector<Scalar> below = makeVector<Scalar>(
        {static_cast<double>(std::nextafter(static_cast<Scalar>(1e-4),
                                            static_cast<Scalar>(0))), 1.0});
    const Vector<Scalar> above = makeVector<Scalar>(
        {static_cast<double>(std::nextafter(
            static_cast<Scalar>(1e-4), std::numeric_limits<Scalar>::infinity())), 1.0});

    const Scalar equalRatio = relativeSquaredNorm(current, equal);
    if constexpr(std::is_same<Scalar, double>::value) {
        // The difference is exactly 1e-4 and the current norm is 1, so the
        // manual relative squared norm is exactly 1e-8.
        if(!check(equalRatio == 1e-8, "double relative norm is not exactly 1e-8")) return false;
    } else {
        // float(1e-4)^2 is below the double threshold; exact equality is only
        // representable in the double case.
        if(!check(static_cast<double>(equalRatio) < 1e-8,
                  "float relative norm is not below 1e-8")) return false;
    }
    if(!check(relativeSquaredNorm(current, below) < 1e-8,
              "relative norm just below 1e-8 is not below threshold")) return false;
    if(!check(relativeSquaredNorm(current, above) > 1e-8,
              "relative norm just above 1e-8 is not above threshold")) return false;

    if constexpr(std::is_same<Scalar, double>::value) {
        if(!expectConverged(current, equal, 0.0, false,
                            "relative norm equal to 1e-8 must not converge")) return false;
    } else {
        if(!expectConverged(current, equal, 0.0, true,
                            "float relative norm below 1e-8 must converge")) return false;
    }
    if(!expectConverged(current, below, 0.0, true,
                        "relative norm below 1e-8 must converge")) return false;
    if(!expectConverged(current, above, 0.0, false,
                        "relative norm above 1e-8 must not converge")) return false;
    return true;
}

template<typename Scalar>
bool testConvergenceLikelihoodThresholds() {
    const Vector<Scalar> current = makeVector<Scalar>({0.25, -0.5, 0.75});
    const Vector<Scalar> previous = current;
    if(!check(relativeSquaredNorm(current, previous) == static_cast<Scalar>(0),
              "stable fixture has a nonzero relative norm")) return false;

    const double below1e4 = std::nextafter(1e-4, 0.0);
    const double above1e4 = std::nextafter(1e-4, std::numeric_limits<double>::infinity());
    const double below1e2 = std::nextafter(1e-2, 0.0);
    const double above1e2 = std::nextafter(1e-2, std::numeric_limits<double>::infinity());

    if(!expectConverged(current, previous, 0.0, true,
                        "zero log-likelihood change must converge")) return false;
    if(!expectConverged(current, previous, below1e4, true,
                        "positive dlogL just below 1e-4 must converge")) return false;
    if(!expectConverged(current, previous, 1e-4, false,
                        "positive dlogL equal to 1e-4 must not converge")) return false;
    if(!expectConverged(current, previous, above1e4, false,
                        "positive dlogL just above 1e-4 must not converge")) return false;
    if(!expectConverged(current, previous, -below1e4, true,
                        "negative dlogL just below 1e-4 must converge")) return false;
    if(!expectConverged(current, previous, -1e-4, true,
                        "negative dlogL equal to 1e-4 must converge")) return false;
    if(!expectConverged(current, previous, -above1e4, true,
                        "negative dlogL just above 1e-4 must converge")) return false;

    if(!expectConverged(current, previous, 1e-3, false,
                        "positive intermediate dlogL must not converge")) return false;
    if(!expectConverged(current, previous, -1e-3, true,
                        "negative intermediate dlogL must converge")) return false;

    if(!expectConverged(current, previous, below1e2, false,
                        "positive dlogL just below 1e-2 must not converge")) return false;
    if(!expectConverged(current, previous, -below1e2, true,
                        "negative dlogL just below 1e-2 must converge")) return false;
    if(!expectConverged(current, previous, 1e-2, false,
                        "positive dlogL equal to 1e-2 must not converge")) return false;
    if(!expectConverged(current, previous, -1e-2, false,
                        "negative dlogL equal to 1e-2 must not converge")) return false;
    if(!expectConverged(current, previous, above1e2, false,
                        "positive dlogL just above 1e-2 must not converge")) return false;
    if(!expectConverged(current, previous, -above1e2, false,
                        "negative dlogL just above 1e-2 must not converge")) return false;
    return true;
}

template<typename Scalar>
bool testConvergenceRequiresBothConditions() {
    const Vector<Scalar> current = makeVector<Scalar>({0.0, 1.0});
    const Vector<Scalar> moved = makeVector<Scalar>(
        {static_cast<double>(std::nextafter(
            static_cast<Scalar>(1e-4), std::numeric_limits<Scalar>::infinity())), 1.0});
    const Vector<Scalar> stable = current;

    if(!check(relativeSquaredNorm(current, moved) > 1e-8,
              "moved fixture is not above the relative threshold")) return false;
    if(!expectConverged(current, moved, 0.0, false,
                        "relative change above 1e-8 must prevent convergence")) return false;
    if(!expectConverged(current, moved, -1e-3, false,
                        "relative change above 1e-8 must prevent convergence despite dlogL")) {
        return false;
    }
    if(!expectConverged(current, stable, 1e-3, false,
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
    fixture.components[0] = (Eigen::MatrixXd(4, 4) <<
        1.0, 0.2, 0.1, 0.0,
        0.2, 1.1, 0.3, 0.1,
        0.1, 0.3, 0.9, 0.2,
        0.0, 0.1, 0.2, 1.2).finished();
    // Deliberately unused: the component indices skip this position.
    fixture.components[1] = 0.5 * Eigen::MatrixXd::Identity(4, 4);
    fixture.components[2] = (Eigen::MatrixXd(4, 4) <<
        1.3, 0.1, 0.0, 0.2,
        0.1, 0.8, 0.2, 0.0,
        0.0, 0.2, 1.4, 0.1,
        0.2, 0.0, 0.1, 0.7).finished();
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
    fixture.components[1] = (Eigen::MatrixXd(5, 5) <<
        1.0, 0.15, 0.05, 0.0, 0.1,
        0.15, 1.2, 0.2, 0.05, 0.0,
        0.05, 0.2, 0.9, 0.1, 0.05,
        0.0, 0.05, 0.1, 1.1, 0.15,
        0.1, 0.0, 0.05, 0.15, 1.0).finished();
    fixture.components[2] = 0.6 * Eigen::MatrixXd::Identity(5, 5);
    fixture.components[3] = (Eigen::MatrixXd(5, 5) <<
        1.3, 0.1, 0.0, 0.2, 0.05,
        0.1, 0.8, 0.2, 0.0, 0.1,
        0.0, 0.2, 1.4, 0.1, 0.0,
        0.2, 0.0, 0.1, 0.7, 0.1,
        0.05, 0.1, 0.0, 0.1, 1.2).finished();
    fixture.components[4] = 0.75 * Eigen::MatrixXd::Identity(5, 5);
    fixture.indices = {1, 3};
    fixture.names = {"unused0", "V(G1)", "unused2", "V(G2)", "unused4"};
    fixture.covariates = Eigen::MatrixXd::Ones(5, 1);
    fixture.phenotype = (Eigen::VectorXd(5) <<
        0.8, -1.1, 0.4, 1.6, -0.3).finished();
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

// Independent restatement of V, its inverse and log determinant, P and its
// determinants, Py, and the AI/Fisher matrices from their definitions.
DriverOracle buildOracle(const DriverFixture &fixture, const Eigen::VectorXd &variance) {
    const int sampleCount = static_cast<int>(fixture.covariates.rows());
    const int componentCount = static_cast<int>(fixture.indices.size());
    DriverOracle oracle;

    Eigen::MatrixXd V = Eigen::MatrixXd::Zero(sampleCount, sampleCount);
    for(int i = 0; i < componentCount; i++) {
        V += variance[i] * fixture.components[fixture.indices[i]];
    }
    oracle.inverseV = V.inverse();
    const double logdetV = V.ldlt().vectorD().array().log().sum();
    oracle.inverseVX = oracle.inverseV * fixture.covariates;
    const Eigen::MatrixXd XtViX = fixture.covariates.transpose() * oracle.inverseVX;
    const double logdetX = std::log(XtViX(0, 0));
    // The legacy slot named Xt_Vi_X_i holds its inverse after calcu_P.
    oracle.inverseXtVX = XtViX.inverse();
    oracle.projection = oracle.inverseV
        - oracle.inverseVX * oracle.inverseXtVX * oracle.inverseVX.transpose();
    oracle.Py = oracle.projection * fixture.phenotype;
    oracle.logLikelihood = -0.5 * (logdetX + logdetV
        + (fixture.phenotype.transpose() * oracle.Py)(0, 0));

    Eigen::MatrixXd APy(sampleCount, componentCount);
    oracle.traces.resize(componentCount);
    oracle.scores.resize(componentCount);
    oracle.aiInformation.resize(componentCount, componentCount);
    oracle.fisherInformation.resize(componentCount, componentCount);
    for(int i = 0; i < componentCount; i++) {
        const Eigen::MatrixXd &component = fixture.components[fixture.indices[i]];
        APy.col(i) = component * oracle.Py;
        oracle.traces(i) = (oracle.projection * component).trace();
        oracle.scores(i) = (oracle.Py.transpose() * component * oracle.Py)(0, 0);
    }
    for(int i = 0; i < componentCount; i++) {
        for(int j = 0; j < componentCount; j++) {
            oracle.aiInformation(i, j) = 0.5
                * (APy.col(i).transpose() * oracle.projection * APy.col(j))(0, 0);
            oracle.fisherInformation(i, j) = (oracle.projection
                * fixture.components[fixture.indices[i]] * oracle.projection
                * fixture.components[fixture.indices[j]]).trace();
        }
    }
    return oracle;
}

template<typename Scalar>
std::vector<REMLOptimizer::Matrix<Scalar>> castComponents(const DriverFixture &fixture) {
    std::vector<REMLOptimizer::Matrix<Scalar>> components(fixture.components.size());
    for(size_t i = 0; i < fixture.components.size(); i++) {
        components[i] = fixture.components[i].template cast<Scalar>();
    }
    return components;
}

template<typename Scalar>
REMLOptimizer::Vector<Scalar> castVector(const Eigen::VectorXd &values) {
    REMLOptimizer::Vector<Scalar> result(values.size());
    for(int i = 0; i < values.size(); i++) result[i] = static_cast<Scalar>(values[i]);
    return result;
}

template<typename Actual, typename Expected>
bool expectClose(const Actual &actual, const Expected &expected, double tolerance,
                 const char *label) {
    const Eigen::MatrixXd actualDouble = actual.template cast<double>();
    const Eigen::MatrixXd expectedDouble = expected.template cast<double>();
    if(actualDouble.rows() != expectedDouble.rows()
       || actualDouble.cols() != expectedDouble.cols()) {
        std::cerr << label << ": shape mismatch" << std::endl;
        return false;
    }
    const double scale = std::max(1.0, expectedDouble.norm());
    const double difference = (actualDouble - expectedDouble).norm();
    if(difference <= tolerance * scale) return true;
    std::cerr << label << ": norm difference " << difference << " exceeds "
              << tolerance * scale << std::endl;
    return false;
}

template<typename Actual, typename Expected>
bool expectExact(const Actual &actual, const Expected &expected, const char *label) {
    const Eigen::MatrixXd actualDouble = actual.template cast<double>();
    const Eigen::MatrixXd expectedDouble = expected.template cast<double>();
    if(actualDouble.rows() != expectedDouble.rows()
       || actualDouble.cols() != expectedDouble.cols()) {
        std::cerr << label << ": shape mismatch" << std::endl;
        return false;
    }
    if((actualDouble.array() == expectedDouble.array()).all()) return true;
    std::cerr << label << ": values differ" << std::endl;
    return false;
}

bool expectDouble(double actual, double expected, double tolerance, const char *label) {
    const double scale = std::max(1.0, std::fabs(expected));
    if(std::fabs(actual - expected) <= tolerance * scale) return true;
    std::cerr << label << ": actual " << actual << ", expected " << expected << std::endl;
    return false;
}

template<typename Scalar>
double driverTolerance() {
    return std::is_same<Scalar, double>::value ? 1e-8 : 1e-4;
}

template<typename Scalar>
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

    if(!expectExact(variance, initialVariance,
                    "fixed variance was not restored exactly")) return false;
    if(!check(result.method == 0, "fixed-variance run changed the method")) return false;
    if(!check(!result.informationNotInvertible,
              "fixed-variance run unexpectedly flagged information failure")) return false;
    if(!expectClose(inverseV, oracle.inverseV, tolerance, "fixed inverse V")) return false;
    if(!expectClose(inverseVX, oracle.inverseVX, tolerance, "fixed Vi_X")) return false;
    if(!expectClose(inverseXtVX, oracle.inverseXtVX, tolerance, "fixed Xt_Vi_X_i")) {
        return false;
    }
    if(!expectClose(projection, oracle.projection, tolerance, "fixed P")) return false;
    if(!expectClose(Py, oracle.Py, tolerance, "fixed Py")) return false;
    if(!expectClose(information, oracle.aiInformation.inverse(), tolerance,
                    "fixed AI information")) return false;
    return expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                        "fixed log likelihood");
}

template<typename Scalar>
bool testEmWarmUpDriver() {
    const DriverFixture fixture = fiveComponentFixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(2) << 0.45, 0.3).finished();
    const DriverOracle oracle = buildOracle(fixture, initial);
    const double tolerance = driverTolerance<Scalar>();

    Eigen::VectorXd expected = initial;
    for(int i = 0; i < initial.size(); i++) {
        expected[i] = initial[i] - initial[i] * initial[i]
            * (oracle.traces[i] - oracle.scores[i]) / fixture.covariates.rows();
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

    if(!check(result.method == 2, "maxIter=1 EM warm-up did not leave method 2")) {
        return false;
    }
    if(!check(!result.informationNotInvertible,
              "EM warm-up unexpectedly flagged information failure")) return false;
    if(!expectClose(variance, expected, tolerance, "EM warm-up update")) return false;
    if(!expectClose(Py, oracle.Py, tolerance, "EM warm-up Py")) return false;
    if(!expectExact(information, untouchedInformation,
                    "EM warm-up without convergence touched Hi")) return false;
    if(!expectClose(projection, oracle.projection, tolerance, "EM warm-up P")) return false;
    return expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                        "EM warm-up log likelihood");
}

template<typename Scalar>
bool testPriorOneStepAiDriver() {
    const DriverFixture fixture = twoComponentFixture();
    const Eigen::VectorXd initial = (Eigen::VectorXd(2) << 0.6, 0.4).finished();
    const DriverOracle oracle = buildOracle(fixture, initial);
    const double tolerance = driverTolerance<Scalar>();

    Eigen::VectorXd scores = oracle.scores;
    for(int i = 0; i < scores.size(); i++) {
        scores[i] = -0.5 * (oracle.traces[i] - scores[i]);
    }
    const Eigen::VectorXd expected = initial
        + 0.316 * (oracle.aiInformation.inverse() * scores);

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

    if(!check(result.method == 0, "prior one-step AI changed the method")) return false;
    if(!check(!result.informationNotInvertible,
              "prior one-step AI unexpectedly flagged information failure")) return false;
    if(!expectClose(variance, expected, tolerance, "prior one-step AI update")) return false;
    if(!expectClose(Py, oracle.Py, tolerance, "prior one-step AI Py")) return false;
    if(!expectClose(information, oracle.aiInformation.inverse(), tolerance,
                    "prior one-step AI information")) return false;
    return expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                        "prior one-step log likelihood");
}

template<typename Scalar>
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

    if(!check(result.method == 2, "converged EM changed the method")) return false;
    if(!check(!result.informationNotInvertible,
              "converged EM unexpectedly flagged information failure")) return false;
    if(!expectClose(variance, initial, tolerance, "converged EM variance")) return false;
    if(!expectClose(information, 2.0 * oracle.fisherInformation.inverse(), tolerance,
                    "converged EM final information")) return false;
    return expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                        "converged EM log likelihood");
}

template<typename Scalar>
bool runAll() {
    return testConvergenceRelativeThreshold<Scalar>() &&
        testConvergenceLikelihoodThresholds<Scalar>() &&
        testConvergenceRequiresBothConditions<Scalar>() &&
        testFixedVarianceDriver<Scalar>() &&
        testEmWarmUpDriver<Scalar>() &&
        testPriorOneStepAiDriver<Scalar>() &&
        testConvergedEmDriver<Scalar>();
}

}

int main() {
    bool passed = true;
    if(!testRestrictedLogLikelihood()) {
        std::cerr << "restricted log likelihood checks failed" << std::endl;
        passed = false;
    }
    if(!testNonnegativeLikelihoodRatio()) {
        std::cerr << "likelihood ratio checks failed" << std::endl;
        passed = false;
    }
    if(!runAll<float>()) {
        std::cerr << "float optimizer checks failed" << std::endl;
        passed = false;
    }
    if(!runAll<double>()) {
        std::cerr << "double optimizer checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
