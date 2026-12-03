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

std::string stripAnsi(std::string text) {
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
bool expectClose(const Actual& actual, const Expected& expected, double tolerance,
                 const std::string& label) {
    const Eigen::MatrixXd actualDouble = actual.template cast<double>();
    const Eigen::MatrixXd expectedDouble = expected.template cast<double>();
    if (actualDouble.rows() != expectedDouble.rows() ||
        actualDouble.cols() != expectedDouble.cols()) {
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
bool expectExact(const Actual& actual, const Expected& expected,
                 const std::string& label) {
    const Eigen::MatrixXd actualDouble = actual.template cast<double>();
    const Eigen::MatrixXd expectedDouble = expected.template cast<double>();
    if (actualDouble.rows() != expectedDouble.rows() ||
        actualDouble.cols() != expectedDouble.cols()) {
        std::cerr << label << ": shape mismatch" << std::endl;
        return false;
    }
    if ((actualDouble.array() == expectedDouble.array()).all()) return true;
    std::cerr << label << ": values differ" << std::endl;
    return false;
}

bool expectDouble(double actual, double expected, double tolerance,
                  const std::string& label) {
    const double scale = std::max(1.0, std::fabs(expected));
    if (std::fabs(actual - expected) <= tolerance * scale) return true;
    std::cerr << label << ": actual " << actual << ", expected " << expected
              << std::endl;
    return false;
}

bool expectContains(const std::string& console, const std::string& text,
                    const std::string& label) {
    if (console.find(text) != std::string::npos) return true;
    std::cerr << label << ": console does not contain [" << text << "]\n"
              << console << std::endl;
    return false;
}

template <typename Scalar>
double toleranceFor() {
    return std::is_same<Scalar, double>::value ? 1e-8 : 1e-4;
}

struct DenseFixture {
    std::vector<Eigen::MatrixXd> components;
    std::vector<int> indices;
    std::vector<std::string> names;
    Eigen::MatrixXd covariates;
    Eigen::VectorXd phenotype;
};

// Two mixed identity/correlation components with a one-column design. The
// information matrix is invertible because the components are not multiples of
// one another.
DenseFixture mixedFixture() {
    DenseFixture fixture;
    fixture.components.resize(2);
    fixture.components[0] = (Eigen::MatrixXd(5, 5) << 1.0, 0.2, 0.1, 0.0, 0.0,
                             0.2, 1.1, 0.25, 0.05, 0.0,
                             0.1, 0.25, 0.9, 0.1, 0.05,
                             0.0, 0.05, 0.1, 1.2, 0.15,
                             0.0, 0.0, 0.05, 0.15, 1.05)
                                .finished();
    fixture.components[1] = Eigen::MatrixXd::Identity(5, 5);
    fixture.indices = {0, 1};
    fixture.names = {"V(G)", "V(e)"};
    fixture.covariates = Eigen::MatrixXd::Ones(5, 1);
    fixture.phenotype = (Eigen::VectorXd(5) << 0.8, -1.1, 0.4, 1.6, -0.3).finished();
    return fixture;
}

// A single identity component whose EM update is an exact fixed point when the
// phenotype is centred and its sum of squares equals n - 1. With a one-column
// design of ones and five samples, the projection trace equals the score.
DenseFixture fixedPointFixture() {
    DenseFixture fixture;
    fixture.components.resize(1);
    fixture.components[0] = Eigen::MatrixXd::Identity(5, 5);
    fixture.indices = {0};
    fixture.names = {"V(e)"};
    fixture.covariates = Eigen::MatrixXd::Ones(5, 1);
    fixture.phenotype = (Eigen::VectorXd(5) << 1.0, -1.0, 1.0, -1.0, 0.0).finished();
    return fixture;
}

// Three identity components. The initial variances put two components below
// zero; both EM updates stay negative and the third update stays positive.
DenseFixture constraintFixture() {
    DenseFixture fixture;
    fixture.components.assign(3, Eigen::MatrixXd::Identity(4, 4));
    fixture.indices = {0, 1, 2};
    fixture.names = {"V(G1)", "V(G2)", "V(e)"};
    fixture.covariates = Eigen::MatrixXd::Ones(4, 1);
    fixture.phenotype = (Eigen::VectorXd(4) << 1.0, -1.0, 0.0, 0.0).finished();
    return fixture;
}

struct BivariateFixture {
    std::vector<Eigen::MatrixXd> components;
    std::vector<int> indices;
    std::vector<std::string> names;
    Eigen::MatrixXd covariates;
    Eigen::VectorXd phenotype;
    BivariateREML::CorrelationLayout layout;
};

// Two residual identity blocks on the diagonal with no genetic component.
BivariateFixture bivariateMixedFixture() {
    BivariateFixture fixture;
    fixture.components.assign(2, Eigen::MatrixXd::Zero(6, 6));
    fixture.components[0].topLeftCorner(3, 3) =
        (Eigen::MatrixXd(3, 3) << 1.0, 0.2, 0.1, 0.2, 1.1, 0.25, 0.1, 0.25,
         0.9)
            .finished();
    fixture.components[1].bottomRightCorner(3, 3) =
        (Eigen::MatrixXd(3, 3) << 1.2, 0.15, 0.05, 0.15, 0.9, 0.2, 0.05, 0.2,
         1.05)
            .finished();
    fixture.indices = {0, 1};
    fixture.names = {"V(e)_tr1", "V(e)_tr2"};
    fixture.covariates = Eigen::MatrixXd::Ones(6, 1);
    fixture.phenotype = (Eigen::VectorXd(6) << 0.5, -1.0, 1.3, -0.4, 0.9, 0.2)
                            .finished();
    fixture.layout = BivariateREML::CorrelationLayout{{0}, {1}, {}};
    return fixture;
}

// A six-sample bivariate fixture that is the analogue of fixedPointFixture.
BivariateFixture bivariateFixedPointFixture() {
    BivariateFixture fixture;
    fixture.components.resize(1);
    fixture.components[0] = Eigen::MatrixXd::Identity(5, 5);
    fixture.indices = {0};
    fixture.names = {"V(e)"};
    fixture.covariates = Eigen::MatrixXd::Ones(5, 1);
    fixture.phenotype = (Eigen::VectorXd(5) << 1.0, -1.0, 1.0, -1.0, 0.0).finished();
    return fixture;
}

// Three components where the trait-1 list has two negative variances and the
// trait-2 list is a separate component. The legacy marker uses each list's
// local loop index, so the constraint count is two and exceeds half of the
// three components.
BivariateFixture bivariateHalfConstraintFixture() {
    BivariateFixture fixture;
    fixture.components.assign(3, Eigen::MatrixXd::Zero(6, 6));
    fixture.components[0] = Eigen::MatrixXd::Identity(6, 6);
    fixture.components[1] = Eigen::MatrixXd::Identity(6, 6);
    fixture.components[2] = 10.0 * Eigen::MatrixXd::Identity(6, 6);
    fixture.indices = {0, 1, 2};
    fixture.names = {"V(G1)", "V(G2)", "V(e)"};
    fixture.covariates = Eigen::MatrixXd::Ones(6, 1);
    fixture.phenotype = (Eigen::VectorXd(6) << 1.0, -1.0, 0.0, 1.0, -1.0, 0.0)
                            .finished();
    fixture.layout = BivariateREML::CorrelationLayout{{0, 1}, {2}, {}};
    return fixture;
}

template <typename Scalar>
std::vector<REMLOptimizer::Matrix<Scalar>> castComponents(
    const std::vector<Eigen::MatrixXd>& dense) {
    std::vector<REMLOptimizer::Matrix<Scalar>> result(dense.size());
    for (std::size_t i = 0; i < dense.size(); i++) {
        result[i] = dense[i].template cast<Scalar>();
    }
    return result;
}

template <typename Scalar>
BivariateREML::Components<Scalar> sparseComponents(
    const std::vector<Eigen::MatrixXd>& dense) {
    BivariateREML::Components<Scalar> result(dense.size());
    for (std::size_t k = 0; k < dense.size(); k++) {
        BivariateREML::Sparse<Scalar> sparse(dense[k].rows(), dense[k].cols());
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
REMLOptimizer::Vector<Scalar> initialVector(
    std::initializer_list<double> values) {
    REMLOptimizer::Vector<Scalar> result(static_cast<int>(values.size()));
    int index = 0;
    for (double value : values) result[index++] = static_cast<Scalar>(value);
    return result;
}

template <typename Scalar>
struct Outcome {
    REMLOptimizer::UnivariateResult result;
    REMLOptimizer::Matrix<Scalar> inverseV;
    REMLOptimizer::Matrix<Scalar> projection;
    REMLOptimizer::Matrix<Scalar> inverseVX;
    REMLOptimizer::Matrix<Scalar> inverseXtVX;
    REMLOptimizer::Matrix<Scalar> information;
    REMLOptimizer::Vector<Scalar> Py;
    REMLOptimizer::Vector<Scalar> variance;
    std::string console;
};

template <typename Scalar>
Outcome<Scalar> runDense(const DenseFixture& fixture,
                         const std::vector<double>& initial, bool priorVariance,
                         bool noConstraint,
                         const REMLOptimizer::UnivariateOptions& options,
                         bool withinFamily, bool captureOutput = true) {
    const std::vector<REMLOptimizer::Matrix<Scalar>> components =
        castComponents<Scalar>(fixture.components);
    const REMLOptimizer::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLOptimizer::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    REMLOptimizer::Vector<Scalar> variance(static_cast<int>(initial.size()));
    const int numComponents = static_cast<int>(variance.size());
    for (int i = 0; i < numComponents; i++) {
        variance[i] = static_cast<Scalar>(initial[i]);
    }

    Outcome<Scalar> outcome;
    std::ostringstream captured;
    std::streambuf* saved = nullptr;
    if (captureOutput) saved = std::cout.rdbuf(captured.rdbuf());
    if (withinFamily) {
        const BivariateREML::Components<Scalar> sparse =
            sparseComponents<Scalar>(fixture.components);
        const REMLOptimizer::WithinFamilyInput<Scalar> input{
            sparse, fixture.indices, covariates, phenotype, fixture.names, 1.0,
            priorVariance, noConstraint};
        outcome.result = REMLOptimizer::runWithinFamily(
            input, options, outcome.inverseV, outcome.projection, outcome.inverseVX,
            outcome.inverseXtVX, outcome.information, outcome.Py, variance);
    } else {
        const REMLOptimizer::UnivariateInput<Scalar> input{
            components, fixture.indices, covariates, phenotype, fixture.names, 1.0,
            priorVariance, noConstraint};
        outcome.result = REMLOptimizer::runUnivariate(
            input, options, outcome.inverseV, outcome.projection, outcome.inverseVX,
            outcome.inverseXtVX, outcome.information, outcome.Py, variance);
    }
    outcome.variance = variance;
    if (captureOutput) {
        std::cout.rdbuf(saved);
        outcome.console = stripAnsi(captured.str());
    }
    return outcome;
}

template <typename Scalar>
Outcome<Scalar> runSparse(const BivariateFixture& fixture,
                          const std::vector<double>& initial, bool priorVariance,
                          bool noConstraint, bool noCorrelationConstraint,
                          const REMLOptimizer::UnivariateOptions& options,
                          bool captureOutput = true) {
    BivariateREML::Components<Scalar> components =
        sparseComponents<Scalar>(fixture.components);
    const REMLOptimizer::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLOptimizer::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    REMLOptimizer::Vector<Scalar> variance(static_cast<int>(initial.size()));
    const int numComponents = static_cast<int>(variance.size());
    for (int i = 0; i < numComponents; i++) {
        variance[i] = static_cast<Scalar>(initial[i]);
    }
    BivariateREML::CorrelationLayout layout = fixture.layout;
    BivariateREML::CorrelationLayout originalLayout = fixture.layout;
    const std::vector<double> fixedValues;
    const BivariateREML::Components<Scalar> originalComponents = components;
    int vInverseMethod = 0;
    const REMLOptimizer::BivariateInput<Scalar> input{
        components, fixture.indices, layout, covariates, phenotype, fixture.names,
        1.0, priorVariance, noConstraint, false, noCorrelationConstraint, false,
        originalLayout, fixedValues, originalComponents, vInverseMethod};

    Outcome<Scalar> outcome;
    std::ostringstream captured;
    std::streambuf* saved = nullptr;
    if (captureOutput) saved = std::cout.rdbuf(captured.rdbuf());
    outcome.result = REMLOptimizer::runBivariate(
        input, options, outcome.inverseV, outcome.projection, outcome.inverseVX,
        outcome.inverseXtVX, outcome.information, outcome.Py, variance);
    outcome.variance = variance;
    if (captureOutput) {
        std::cout.rdbuf(saved);
        outcome.console = stripAnsi(captured.str());
    }
    return outcome;
}

// Independent dense restatement of the driver state at one variance vector.
struct OracleState {
    Eigen::MatrixXd projection;
    Eigen::VectorXd Py;
    Eigen::VectorXd traces;
    Eigen::VectorXd scores;
    Eigen::MatrixXd information;
    double logLikelihood = 0.0;
};

OracleState oracleAt(const std::vector<Eigen::MatrixXd>& components,
                     const std::vector<int>& indices,
                     const Eigen::MatrixXd& covariates,
                     const Eigen::VectorXd& phenotype,
                     const Eigen::VectorXd& variance) {
    const auto sampleCount = static_cast<int>(phenotype.size());
    Eigen::MatrixXd covariance =
        Eigen::MatrixXd::Zero(sampleCount, sampleCount);
    for (std::size_t i = 0; i < indices.size(); i++) {
        covariance += variance[i] * components[indices[i]];
    }
    const Eigen::MatrixXd inverse = covariance.inverse();
    const Eigen::MatrixXd inverseVX = inverse * covariates;
    const Eigen::MatrixXd xtvx = covariates.transpose() * inverseVX;
    const double logdetX = std::log(xtvx.determinant());
    const double logdetV = covariance.ldlt().vectorD().array().log().sum();

    OracleState oracle;
    oracle.projection = inverse - inverseVX * xtvx.inverse() * inverseVX.transpose();
    oracle.Py = oracle.projection * phenotype;
    oracle.logLikelihood =
        -0.5 * (logdetX + logdetV + (phenotype.transpose() * oracle.Py)(0, 0));
    oracle.traces.resize(static_cast<int>(indices.size()));
    oracle.scores.resize(static_cast<int>(indices.size()));
    oracle.information.resize(static_cast<int>(indices.size()),
                              static_cast<int>(indices.size()));
    for (std::size_t i = 0; i < indices.size(); i++) {
        const Eigen::MatrixXd& component = components[indices[i]];
        oracle.traces(i) = (oracle.projection * component).trace();
        oracle.scores(i) = (oracle.Py.transpose() * component * oracle.Py)(0, 0);
    }
    const int numIndices = static_cast<int>(indices.size());
    for (int i = 0; i < numIndices; i++) {
        for (int j = 0; j <= i; j++) {
            const double value =
                (oracle.projection * components[indices[i]] * oracle.projection *
                 components[indices[j]])
                    .trace();
            oracle.information(i, j) = oracle.information(j, i) = value;
        }
    }
    return oracle;
}

OracleState oracleOf(const DenseFixture& fixture,
                     const std::vector<double>& variance) {
    Eigen::VectorXd vector(static_cast<int>(variance.size()));
    const int numValues = static_cast<int>(vector.size());
    for (int i = 0; i < numValues; i++) vector[i] = variance[i];
    return oracleAt(fixture.components, fixture.indices, fixture.covariates,
                    fixture.phenotype, vector);
}

OracleState oracleOf(const BivariateFixture& fixture,
                     const std::vector<double>& variance) {
    Eigen::VectorXd vector(static_cast<int>(variance.size()));
    const int numValues = static_cast<int>(vector.size());
    for (int i = 0; i < numValues; i++) vector[i] = variance[i];
    return oracleAt(fixture.components, fixture.indices, fixture.covariates,
                    fixture.phenotype, vector);
}

Eigen::VectorXd fisherStep(const OracleState& oracle) {
    return oracle.information.inverse() * oracle.scores;
}

// The iteration line is "iter\tlogL\tv0\tv1...\t". The printed values are the
// variances produced in that iteration, while the printed log likelihood is
// the one evaluated at the previous variance.
struct PrintedIteration {
    bool found = false;
    double logLikelihood = 0.0;
    std::vector<double> variance;
};

PrintedIteration printedIteration(const std::string& console, int iteration) {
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
                printed.found = true;
                printed.logLikelihood = std::stod(fields[1]);
                for (std::size_t i = 2; i < fields.size(); i++) {
                    if (fields[i].empty()) continue;
                    printed.variance.push_back(std::stod(fields[i]));
                }
            }
        }
        start = end + 1;
    }
    return printed;
}

bool expectPrintedIteration(const std::string& console, int iteration,
                            const OracleState& oracle,
                            const Eigen::VectorXd& expectedVariance,
                            double tolerance, const std::string& label) {
    const PrintedIteration printed = printedIteration(console, iteration);
    if (!check(printed.found, label + ": iteration line not found")) return false;
    if (!expectDouble(printed.logLikelihood, oracle.logLikelihood, 2e-2,
                      label + " printed log likelihood")) {
        return false;
    }
    if (printed.variance.size() != static_cast<std::size_t>(expectedVariance.size())) {
        std::cerr << label << ": unexpected component count on the iteration line"
                  << std::endl;
        return false;
    }
    const int numExpectedVariances =
        static_cast<int>(expectedVariance.size());
    for (int i = 0; i < numExpectedVariances; i++) {
        if (!expectDouble(printed.variance[static_cast<std::size_t>(i)],
                          expectedVariance[i], tolerance,
                          label + " printed variance")) {
            return false;
        }
    }
    return true;
}

// Independent restatement of the legacy univariate variance constraint.
Eigen::VectorXd constrainUnivariateOracle(Eigen::VectorXd values,
                                          double phenotypicVariance) {
    const double floorValue = phenotypicVariance * 1e-6;
    double delta = 0.0;
    int count = 0;
    std::vector<int> constrained(values.size(), 0);
    const int numValues = static_cast<int>(values.size());
    for (int i = 0; i < numValues; i++) {
        if (values[i] < 0.0) {
            delta += floorValue - values[i];
            values[i] = floorValue;
            constrained[i] = 1;
            count++;
        }
    }
    delta /= (values.size() - count);
    for (int i = 0; i < numValues; i++) {
        if (constrained[i] < 1 && values[i] > delta) values[i] -= delta;
    }
    return values;
}

// Independent restatement of the legacy bivariate variance constraint. The
// marker uses each trait's local loop index and delta is never reset.
Eigen::VectorXd constrainBivariateOracle(Eigen::VectorXd values,
                                         const std::vector<int>& trait1,
                                         const std::vector<int>& trait2,
                                         double phenotypicVariance) {
    const double floorValue = phenotypicVariance * 1e-6;
    double delta = 0.0;
    int count = 0;
    std::vector<int> constrained(values.size(), 0);
    for (std::size_t i = 0; i < trait1.size(); i++) {
        const int position = trait1[i];
        if (values[position] < 0.0) {
            delta += floorValue - values[position];
            values[position] = floorValue;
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
            delta += floorValue - values[position];
            values[position] = floorValue;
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

REMLOptimizer::UnivariateOptions baseOptions(int method, int maxIterations) {
    REMLOptimizer::UnivariateOptions options;
    options.method = method;
    options.maxIterations = maxIterations;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};
    return options;
}

template <typename Scalar>
bool testFisherScoring(const DenseFixture& fixture,
                       const std::vector<double>& initial, bool withinFamily,
                       const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(1, 1);
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome =
        runDense<Scalar>(fixture, initial, true, true, options, withinFamily);
    const double tolerance = toleranceFor<Scalar>();
    const OracleState oracle = oracleOf(fixture, initial);
    const Eigen::VectorXd expected = fisherStep(oracle);

    if (!expectContains(outcome.console, "Prior values of variance components:",
                        label)) {
        return false;
    }
    if (!expectContains(outcome.console, "logL: ", label)) return false;
    if (!check(outcome.result.method == 1, label + ": method changed")) return false;
    if (!check(!outcome.result.informationNotInvertible,
               label + ": information flagged as singular")) {
        return false;
    }
    if (!expectClose(outcome.variance, expected, tolerance, label + " update")) {
        return false;
    }
    if (!expectClose(outcome.information, 2.0 * oracle.information.inverse(),
                     tolerance, label + " information")) {
        return false;
    }
    return expectDouble(outcome.result.logLikelihood, oracle.logLikelihood,
                        tolerance, label + " log likelihood");
}

template <typename Scalar>
bool testFisherScoringBivariate(const BivariateFixture& fixture,
                                const std::vector<double>& initial,
                                const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(1, 1);
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome = runSparse<Scalar>(
        fixture, initial, true, true, true, options);
    const double tolerance = toleranceFor<Scalar>();
    const OracleState oracle = oracleOf(fixture, initial);
    const Eigen::VectorXd expected = fisherStep(oracle);

    if (!expectContains(outcome.console, "logL: ", label)) return false;
    if (!check(outcome.result.method == 1, label + ": method changed")) return false;
    if (!check(!outcome.result.informationNotInvertible,
               label + ": information flagged as singular")) {
        return false;
    }
    if (!expectClose(outcome.variance, expected, tolerance, label + " update")) {
        return false;
    }
    return expectClose(outcome.information, 2.0 * oracle.information.inverse(),
                       tolerance, label + " information");
}

template <typename Scalar>
bool testEmWarmUp(const DenseFixture& fixture, const std::vector<double>& initial,
                  bool withinFamily, const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(0, 1);
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome =
        runDense<Scalar>(fixture, initial, false, true, options, withinFamily);
    const double tolerance = toleranceFor<Scalar>();
    const OracleState oracle = oracleOf(fixture, initial);
    Eigen::VectorXd expected(static_cast<int>(initial.size()));
    const int numComponents = static_cast<int>(expected.size());
    for (int i = 0; i < numComponents; i++) {
        expected[i] = initial[static_cast<std::size_t>(i)] -
                      initial[static_cast<std::size_t>(i)] *
                          initial[static_cast<std::size_t>(i)] *
                          (oracle.traces[i] - oracle.scores[i]) /
                          fixture.phenotype.size();
    }

    if (!expectContains(outcome.console,
                        "Calculating prior values of variance components by EM-REML",
                        label)) {
        return false;
    }
    if (!expectContains(outcome.console, "Updated prior values: ", label)) {
        return false;
    }
    if (!check(outcome.result.method == 2, label + ": warm-up did not use EM")) {
        return false;
    }
    return expectClose(outcome.variance, expected, tolerance, label + " EM update");
}

template <typename Scalar>
bool testEmWarmUpBivariate(const BivariateFixture& fixture,
                           const std::vector<double>& initial,
                           const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(0, 1);
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome = runSparse<Scalar>(
        fixture, initial, false, true, true, options);
    const double tolerance = toleranceFor<Scalar>();
    const OracleState oracle = oracleOf(fixture, initial);
    Eigen::VectorXd expected(static_cast<int>(initial.size()));
    const int numComponents = static_cast<int>(expected.size());
    for (int i = 0; i < numComponents; i++) {
        expected[i] = initial[static_cast<std::size_t>(i)] -
                      initial[static_cast<std::size_t>(i)] *
                          initial[static_cast<std::size_t>(i)] *
                          (oracle.traces[i] - oracle.scores[i]) /
                          fixture.phenotype.size();
    }
    if (!expectContains(outcome.console, "Updated prior values: ", label)) {
        return false;
    }
    if (!check(outcome.result.method == 2, label + ": warm-up did not use EM")) {
        return false;
    }
    return expectClose(outcome.variance, expected, tolerance, label + " EM update");
}

template <typename Scalar>
bool testConvergedEm(const DenseFixture& fixture, bool withinFamily,
                     const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(2, 2);
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome =
        runDense<Scalar>(fixture, {1.0}, true, true, options, withinFamily);
    const double tolerance = toleranceFor<Scalar>();
    const OracleState oracle = oracleOf(fixture, {1.0});

    if (!expectContains(outcome.console, "Log-likelihood ratio converged.",
                        label)) {
        return false;
    }
    if (!check(outcome.result.method == 2, label + ": method changed")) return false;
    if (!expectClose(outcome.variance, initialVector<Scalar>({1.0}), tolerance,
                     label + " fixed point")) {
        return false;
    }
    return expectClose(outcome.information, 2.0 * oracle.information.inverse(),
                       tolerance, label + " final information");
}

template <typename Scalar>
bool testConvergedEmBivariate(const BivariateFixture& fixture,
                              const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(2, 2);
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome = runSparse<Scalar>(
        fixture, {1.0}, true, true, true, options);
    const double tolerance = toleranceFor<Scalar>();
    const OracleState oracle = oracleOf(fixture, {1.0});

    if (!expectContains(outcome.console, "Log-likelihood ratio converged.",
                        label)) {
        return false;
    }
    if (!check(outcome.result.method == 2, label + ": method changed")) return false;
    if (!expectClose(outcome.variance, initialVector<Scalar>({1.0}), tolerance,
                     label + " fixed point")) {
        return false;
    }
    return expectClose(outcome.information, 2.0 * oracle.information.inverse(),
                       tolerance, label + " final information");
}

// Fisher scoring moves the single variance straight to q0 / (n - 1); the
// second iteration prints that fixed point while the likelihood change keeps
// the run from declaring convergence.
template <typename Scalar>
bool testSecondIteration(const DenseFixture& fixture, bool withinFamily,
                         const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(1, 2);
    options.forceConverge = true;
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome =
        runDense<Scalar>(fixture, {3.0}, true, true, options, withinFamily);
    const double tolerance = toleranceFor<Scalar>();
    const OracleState second = oracleOf(fixture, {1.0});
    const Eigen::VectorXd secondUpdate = fisherStep(second);

    if (!expectContains(outcome.console, "Running Fisher-scoring REML algorithm",
                        label)) {
        return false;
    }
    if (!expectContains(outcome.console, "Iter.\tlogL\tV(e)\t", label)) {
        return false;
    }
    if (!expectPrintedIteration(outcome.console, 1, second, secondUpdate, 1e-4,
                                label)) {
        return false;
    }
    if (!expectClose(outcome.variance, secondUpdate, tolerance,
                     label + " second variance")) {
        return false;
    }
    return expectDouble(outcome.result.logLikelihood, second.logLikelihood,
                        tolerance, label + " second log likelihood");
}

template <typename Scalar>
bool testSecondIterationBivariate(const BivariateFixture& fixture,
                                  const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(1, 2);
    options.forceConverge = true;
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome = runSparse<Scalar>(
        fixture, {3.0}, true, true, true, options);
    const double tolerance = toleranceFor<Scalar>();
    const OracleState second = oracleOf(fixture, {1.0});
    const Eigen::VectorXd secondUpdate = fisherStep(second);

    if (!expectContains(outcome.console, "Running Fisher-scoring REML algorithm",
                        label)) {
        return false;
    }
    if (!expectPrintedIteration(outcome.console, 1, second, secondUpdate, 1e-4,
                                label)) {
        return false;
    }
    if (!expectClose(outcome.variance, secondUpdate, tolerance,
                     label + " second variance")) {
        return false;
    }
    return expectDouble(outcome.result.logLikelihood, second.logLikelihood,
                        tolerance, label + " second log likelihood");
}

template <typename Scalar>
bool testNotConvergedWarning(const DenseFixture& fixture, bool withinFamily,
                             const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(0, 1);
    options.forceConverge = true;
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome =
        runDense<Scalar>(fixture, {0.7, 0.3}, true, true, options, withinFamily);
    if (!expectContains(outcome.console,
                        "Warning: Log-likelihood not converged. Results are not reliable.",
                        label)) {
        return false;
    }
    return check(outcome.result.method == 0, label + ": method changed");
}

template <typename Scalar>
bool testNotConvergedWarningBivariate(const BivariateFixture& fixture,
                                      const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(0, 1);
    options.forceConverge = true;
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome =
        runSparse<Scalar>(fixture, {0.7, 0.3}, true, true, true, options);
    if (!expectContains(outcome.console,
                        "Warning: Log-likelihood not converged. Results are not reliable.",
                        label)) {
        return false;
    }
    return check(outcome.result.method == 0, label + ": method changed");
}

template <typename Scalar>
bool testFixedVariance(const DenseFixture& fixture, bool withinFamily,
                       const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(0, 5);
    options.fixedVariance = true;
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome =
        runDense<Scalar>(fixture, {0.7, 0.3}, true, true, options, withinFamily);
    if (!expectContains(outcome.console, "Variance components are fixed at: ",
                        label)) {
        return false;
    }
    if (!expectContains(outcome.console,
                        "Warning: the model is evaluated at fixed variance components.",
                        label)) {
        return false;
    }
    if (!expectExact(outcome.variance, initialVector<Scalar>({0.7, 0.3}),
                     label + " fixed variance")) {
        return false;
    }
    return check(outcome.result.method == 0, label + ": method changed");
}

template <typename Scalar>
bool testFixedVarianceBivariate(const BivariateFixture& fixture,
                                const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(0, 5);
    options.fixedVariance = true;
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome =
        runSparse<Scalar>(fixture, {0.7, 0.3}, true, true, true, options);
    if (!expectContains(outcome.console, "Variance components are fixed at: ",
                        label)) {
        return false;
    }
    if (!expectExact(outcome.variance, initialVector<Scalar>({0.7, 0.3}),
                     label + " fixed variance")) {
        return false;
    }
    return expectContains(outcome.console,
                          "Warning: the model is evaluated at fixed variance components.",
                          label);
}

template <typename Scalar>
bool testConstrainedWarning(const DenseFixture& fixture, bool withinFamily,
                            const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(2, 1);
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome = runDense<Scalar>(
        fixture, {-0.1, -0.1, 3.0}, true, false, options, withinFamily);
    const double tolerance = toleranceFor<Scalar>();
    const OracleState oracle = oracleOf(fixture, {-0.1, -0.1, 3.0});
    const std::vector<double> initial{-0.1, -0.1, 3.0};
    Eigen::VectorXd expected(3);
    for (int i = 0; i < 3; i++) {
        expected[i] = initial[static_cast<std::size_t>(i)] -
                      initial[static_cast<std::size_t>(i)] *
                          initial[static_cast<std::size_t>(i)] *
                          (oracle.traces[i] - oracle.scores[i]) /
                          fixture.phenotype.size();
    }
    expected = constrainUnivariateOracle(expected, 1.0);

    if (!expectContains(outcome.console,
                        "Warning: more than half of the variance components are constrained.",
                        label)) {
        return false;
    }
    return expectClose(outcome.variance, expected, tolerance,
                       label + " constrained EM update");
}

template <typename Scalar>
bool testConstrainedWarningBivariate(const BivariateFixture& fixture,
                                     const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(2, 1);
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome = runSparse<Scalar>(
        fixture, {-0.1, -0.1, 0.3}, true, false, true, options);
    const double tolerance = toleranceFor<Scalar>();
    const OracleState oracle = oracleOf(fixture, {-0.1, -0.1, 0.3});
    const std::vector<double> initial{-0.1, -0.1, 0.3};
    Eigen::VectorXd expected(3);
    for (int i = 0; i < 3; i++) {
        expected[i] = initial[static_cast<std::size_t>(i)] -
                      initial[static_cast<std::size_t>(i)] *
                          initial[static_cast<std::size_t>(i)] *
                          (oracle.traces[i] - oracle.scores[i]) /
                          fixture.phenotype.size();
    }
    expected = constrainBivariateOracle(expected, fixture.layout.trait1,
                                        fixture.layout.trait2, 1.0);

    if (!expectContains(outcome.console,
                        "Warning: more than half of the variance components are constrained.",
                        label)) {
        return false;
    }
    return expectClose(outcome.variance, expected, tolerance,
                       label + " constrained EM update");
}

template <typename Scalar>
bool testForceInformationFailure(const DenseFixture& fixture, bool withinFamily,
                                 int method, const std::string& label) {
    DenseFixture singular = fixture;
    const std::size_t zeroPosition = withinFamily ? 0 : 1;
    singular.components[zeroPosition] = Eigen::MatrixXd::Zero(
        singular.components[zeroPosition].rows(),
        singular.components[zeroPosition].cols());
    REMLOptimizer::UnivariateOptions options = baseOptions(method, 1);
    options.forceConverge = true;
    options.allowConstrainedRun = true;
    const std::vector<double> initial{0.7, 0.3};
    const Outcome<Scalar> outcome =
        runDense<Scalar>(singular, initial, true, true, options, withinFamily);

    if (!expectContains(outcome.console,
                        "Warning: the information matrix is not invertible.",
                        label)) {
        return false;
    }
    if (!check(outcome.result.informationNotInvertible,
               label + ": information failure was not flagged")) {
        return false;
    }
    return expectExact(outcome.variance, initialVector<Scalar>({0.7, 0.3}),
                       label + " failed update changed the variance");
}

template <typename Scalar>
bool testForceInformationFailureBivariate(const BivariateFixture& fixture,
                                          int method, const std::string& label) {
    BivariateFixture singular = fixture;
    singular.components.assign(2, Eigen::MatrixXd::Zero(
                                      singular.phenotype.size(),
                                      singular.phenotype.size()));
    singular.components[0] = Eigen::MatrixXd::Identity(
        singular.phenotype.size(), singular.phenotype.size());
    singular.indices = {0, 1};
    singular.names = {"V(G)", "V(e)"};
    singular.layout = BivariateREML::CorrelationLayout{{}, {}, {}};
    REMLOptimizer::UnivariateOptions options = baseOptions(method, 1);
    options.forceConverge = true;
    options.allowConstrainedRun = true;
    const std::vector<double> initial{0.7, 0.3};
    const Outcome<Scalar> outcome =
        runSparse<Scalar>(singular, initial, true, true, true, options);

    if (!expectContains(outcome.console,
                        "Warning: the information matrix is not invertible.",
                        label)) {
        return false;
    }
    if (!check(outcome.result.informationNotInvertible,
               label + ": information failure was not flagged")) {
        return false;
    }
    return expectExact(outcome.variance, initialVector<Scalar>({0.7, 0.3}),
                       label + " failed update changed the variance");
}

template <typename Scalar>
bool testInformationPreset(const DenseFixture& fixture, bool withinFamily,
                           const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(1, 2);
    options.forceConverge = true;
    options.informationNotInvertible = true;
    options.allowConstrainedRun = true;
    const Outcome<Scalar> outcome =
        runDense<Scalar>(fixture, {0.7, 0.3}, true, true, options, withinFamily);
    if (!check(outcome.result.informationNotInvertible,
               label + ": preset flag was cleared")) {
        return false;
    }
    return expectExact(outcome.variance, initialVector<Scalar>({0.7, 0.3}),
                       label + " preset flag still applied the Fisher step");
}

// Three diagonal components with orthogonal ranges and a block-constant
// design. The third block of the phenotype is constant, so Fisher scoring
// sends the third variance to exactly zero; V loses that block and the next
// inversion fails, exercising the rollback to the previous variance.
DenseFixture singularVarianceFixture() {
    DenseFixture fixture;
    fixture.components.assign(3, Eigen::MatrixXd::Zero(6, 6));
    fixture.components[0].topLeftCorner(2, 2) = Eigen::MatrixXd::Identity(2, 2);
    fixture.components[1].block(2, 2, 2, 2) = Eigen::MatrixXd::Identity(2, 2);
    fixture.components[2].bottomRightCorner(2, 2) = Eigen::MatrixXd::Identity(2, 2);
    fixture.indices = {0, 1, 2};
    fixture.names = {"V(G1)", "V(G2)", "V(e)"};
    fixture.covariates = Eigen::MatrixXd::Zero(6, 3);
    fixture.covariates(0, 0) = 1.0;
    fixture.covariates(1, 0) = 1.0;
    fixture.covariates(2, 1) = 1.0;
    fixture.covariates(3, 1) = 1.0;
    fixture.covariates(4, 2) = 1.0;
    fixture.covariates(5, 2) = 1.0;
    fixture.phenotype =
        (Eigen::VectorXd(6) << 1.0, -1.0, 0.5, -0.5, 2.0, 2.0).finished();
    return fixture;
}

#ifndef _WIN32
struct DeathResult {
    int status = 0;
    std::string output;
};

template <typename Callback>
DeathResult runChild(Callback callback) {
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
        result.status = -1;
        return result;
    }
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        callback();
        _exit(0);
    }
    if (waitpid(child, &result.status, 0) != child) result.status = -1;
    std::ifstream input(path, std::ios::binary);
    result.output = stripAnsi(std::string((std::istreambuf_iterator<char>(input)),
                                          std::istreambuf_iterator<char>()));
    input.close();
    std::error_code error;
    std::filesystem::remove(path, error);
    return result;
}

bool expectFatal(const DeathResult& death, const std::string& message,
                 const std::string& label) {
    if (!check(WIFEXITED(death.status) && WEXITSTATUS(death.status) != 0,
               label + ": child did not exit with a failure (status " +
                   std::to_string(death.status) + ")\n" + death.output)) {
        return false;
    }
    if (death.output.find(message) != std::string::npos) return true;
    std::cerr << label << ": missing [" << message << "] (status " << death.status
              << ", " << death.output.size() << " bytes)\n"
              << death.output << std::endl;
    return false;
}

template <typename Scalar>
bool testFatalInformationUpdate(const DenseFixture& fixture, bool withinFamily,
                                const std::string& label) {
    DenseFixture singular = fixture;
    const std::size_t zeroPosition = withinFamily ? 0 : 1;
    singular.components[zeroPosition] = Eigen::MatrixXd::Zero(
        singular.components[zeroPosition].rows(),
        singular.components[zeroPosition].cols());
    REMLOptimizer::UnivariateOptions options = baseOptions(1, 1);
    const DeathResult death = runChild([&]() {
        const Outcome<Scalar> outcome =
            runDense<Scalar>(singular, {0.7, 0.3}, true, true, options,
                             withinFamily, false);
        (void)outcome;
    });
    return expectFatal(death, "the information matrix is not invertible.", label);
}

template <typename Scalar>
bool testFatalInformationUpdateBivariate(const BivariateFixture& fixture,
                                         const std::string& label) {
    BivariateFixture singular = fixture;
    singular.components.assign(2, Eigen::MatrixXd::Zero(
                                      singular.phenotype.size(),
                                      singular.phenotype.size()));
    singular.components[0] = Eigen::MatrixXd::Identity(
        singular.phenotype.size(), singular.phenotype.size());
    singular.indices = {0, 1};
    singular.names = {"V(G)", "V(e)"};
    singular.layout = BivariateREML::CorrelationLayout{{}, {}, {}};
    REMLOptimizer::UnivariateOptions options = baseOptions(1, 1);
    const DeathResult death = runChild([&]() {
        const Outcome<Scalar> outcome =
            runSparse<Scalar>(singular, {0.7, 0.3}, true, true, true, options,
                              false);
        (void)outcome;
    });
    return expectFatal(death, "the information matrix is not invertible.", label);
}

template <typename Scalar>
bool testFatalAiFailure(const DenseFixture& fixture, bool withinFamily,
                        const std::string& label) {
    DenseFixture singular = fixture;
    const std::size_t zeroPosition = withinFamily ? 0 : 1;
    singular.components[zeroPosition] = Eigen::MatrixXd::Zero(
        singular.components[zeroPosition].rows(),
        singular.components[zeroPosition].cols());
    REMLOptimizer::UnivariateOptions options = baseOptions(0, 1);
    const DeathResult death = runChild([&]() {
        const Outcome<Scalar> outcome =
            runDense<Scalar>(singular, {0.7, 0.3}, true, true, options,
                             withinFamily, false);
        (void)outcome;
    });
    return expectFatal(death, "the information matrix is not invertible.", label);
}

template <typename Scalar>
bool testFatalAiFailureBivariate(const BivariateFixture& fixture,
                                 const std::string& label) {
    BivariateFixture singular = fixture;
    singular.components.assign(2, Eigen::MatrixXd::Zero(
                                      singular.phenotype.size(),
                                      singular.phenotype.size()));
    singular.components[0] = Eigen::MatrixXd::Identity(
        singular.phenotype.size(), singular.phenotype.size());
    singular.indices = {0, 1};
    singular.names = {"V(G)", "V(e)"};
    singular.layout = BivariateREML::CorrelationLayout{{}, {}, {}};
    REMLOptimizer::UnivariateOptions options = baseOptions(0, 1);
    const DeathResult death = runChild([&]() {
        const Outcome<Scalar> outcome =
            runSparse<Scalar>(singular, {0.7, 0.3}, true, true, true, options,
                              false);
        (void)outcome;
    });
    return expectFatal(death, "the information matrix is not invertible.", label);
}

template <typename Scalar>
bool testFatalSingularVariance(const std::string& label) {
    const DenseFixture fixture = singularVarianceFixture();
    REMLOptimizer::UnivariateOptions options = baseOptions(2, 1);
    const DeathResult death = runChild([&]() {
        const Outcome<Scalar> outcome =
            runDense<Scalar>(fixture, {0.7, 0.5, 0.0}, true, true, options,
                             false, false);
        (void)outcome;
    });
    return expectFatal(death, "V matrix is not positive-definite.", label);
}

template <typename Scalar>
bool testFatalConstrainedRun(const DenseFixture& fixture, bool withinFamily,
                             const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(2, 1);
    options.allowConstrainedRun = false;
    const DeathResult death = runChild([&]() {
        const Outcome<Scalar> outcome = runDense<Scalar>(
            fixture, {-0.1, -0.1, 3.0}, true, false, options, withinFamily, false);
        (void)outcome;
    });
    return expectFatal(death,
                       "analysis stopped because more than half of the variance components are constrained.",
                       label);
}

template <typename Scalar>
bool testFatalConstrainedRunBivariate(const BivariateFixture& fixture,
                                      const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(2, 1);
    options.allowConstrainedRun = false;
    const DeathResult death = runChild([&]() {
        const Outcome<Scalar> outcome = runSparse<Scalar>(
            fixture, {-0.1, -0.1, 0.3}, true, false, true, options, false);
        (void)outcome;
    });
    return expectFatal(death,
                       "analysis stopped because more than half of the variance components are constrained.",
                       label);
}

template <typename Scalar>
bool testFatalNoConvergence(const DenseFixture& fixture, bool withinFamily,
                            const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(0, 2);
    const DeathResult death = runChild([&]() {
        const Outcome<Scalar> outcome =
            runDense<Scalar>(fixture, {0.7, 0.3}, true, true, options,
                             withinFamily, false);
        (void)outcome;
    });
    return expectFatal(death,
                       "Log-likelihood not converged (stop after 2 iteractions).",
                       label);
}

template <typename Scalar>
bool testFatalNoConvergenceBivariate(const BivariateFixture& fixture,
                                     const std::string& label) {
    REMLOptimizer::UnivariateOptions options = baseOptions(0, 2);
    const DeathResult death = runChild([&]() {
        const Outcome<Scalar> outcome =
            runSparse<Scalar>(fixture, {0.7, 0.3}, true, true, true, options,
                              false);
        (void)outcome;
    });
    return expectFatal(death,
                       "Log-likelihood not converged (stop after 2 iteractions).",
                       label);
}
#endif

template <typename Scalar>
bool runAll(const std::string& suffix) {
    const DenseFixture mixed = mixedFixture();
    const DenseFixture fixedPoint = fixedPointFixture();
    const DenseFixture constraint = constraintFixture();
    const BivariateFixture bivariateMixed = bivariateMixedFixture();
    const BivariateFixture bivariateFixedPoint = bivariateFixedPointFixture();
    const BivariateFixture bivariateHalfConstraint =
        bivariateHalfConstraintFixture();
    bool passed = true;

    if (!testFisherScoring<Scalar>(mixed, {0.7, 0.3}, false,
                                   "fisher univariate " + suffix)) {
        passed = false;
    }
    if (!testFisherScoring<Scalar>(mixed, {0.7, 0.3}, true,
                                   "fisher within-family " + suffix)) {
        passed = false;
    }
    if (!testFisherScoringBivariate<Scalar>(bivariateMixed, {0.7, 0.3},
                                            "fisher bivariate " + suffix)) {
        passed = false;
    }
    if (!testEmWarmUp<Scalar>(mixed, {0.7, 0.3}, false,
                              "EM warm-up univariate " + suffix)) {
        passed = false;
    }
    if (!testEmWarmUp<Scalar>(mixed, {0.7, 0.3}, true,
                              "EM warm-up within-family " + suffix)) {
        passed = false;
    }
    if (!testEmWarmUpBivariate<Scalar>(bivariateMixed, {0.7, 0.3},
                                       "EM warm-up bivariate " + suffix)) {
        passed = false;
    }
    if (!testConvergedEm<Scalar>(fixedPoint, false,
                                 "converged EM univariate " + suffix)) {
        passed = false;
    }
    if (!testConvergedEm<Scalar>(fixedPoint, true,
                                 "converged EM within-family " + suffix)) {
        passed = false;
    }
    if (!testConvergedEmBivariate<Scalar>(bivariateFixedPoint,
                                          "converged EM bivariate " + suffix)) {
        passed = false;
    }
    if (!testSecondIteration<Scalar>(fixedPoint, false,
                                     "second iteration univariate " + suffix)) {
        passed = false;
    }
    if (!testSecondIteration<Scalar>(fixedPoint, true,
                                     "second iteration within-family " + suffix)) {
        passed = false;
    }
    if (!testSecondIterationBivariate<Scalar>(
            bivariateFixedPoint, "second iteration bivariate " + suffix)) {
        passed = false;
    }
    if (!testNotConvergedWarning<Scalar>(mixed, false,
                                         "not converged univariate " + suffix)) {
        passed = false;
    }
    if (!testNotConvergedWarning<Scalar>(mixed, true,
                                         "not converged within-family " + suffix)) {
        passed = false;
    }
    if (!testNotConvergedWarningBivariate<Scalar>(
            bivariateMixed, "not converged bivariate " + suffix)) {
        passed = false;
    }
    if (!testFixedVariance<Scalar>(mixed, false,
                                   "fixed variance univariate " + suffix)) {
        passed = false;
    }
    if (!testFixedVariance<Scalar>(mixed, true,
                                   "fixed variance within-family " + suffix)) {
        passed = false;
    }
    if (!testFixedVarianceBivariate<Scalar>(bivariateMixed,
                                            "fixed variance bivariate " + suffix)) {
        passed = false;
    }
    if (!testConstrainedWarning<Scalar>(constraint, false,
                                        "constrained univariate " + suffix)) {
        passed = false;
    }
    if (!testConstrainedWarning<Scalar>(constraint, true,
                                        "constrained within-family " + suffix)) {
        passed = false;
    }
    if (!testConstrainedWarningBivariate<Scalar>(
            bivariateHalfConstraint, "constrained bivariate " + suffix)) {
        passed = false;
    }
    if (!testForceInformationFailure<Scalar>(mixed, false, 1,
                                             "Fisher information failure univariate " + suffix)) {
        passed = false;
    }
    if (!testForceInformationFailure<Scalar>(mixed, true, 1,
                                             "Fisher information failure within-family " + suffix)) {
        passed = false;
    }
    if (!testForceInformationFailureBivariate<Scalar>(
            bivariateMixed, 1, "Fisher information failure bivariate " + suffix)) {
        passed = false;
    }
    if (!testForceInformationFailure<Scalar>(mixed, false, 0,
                                             "AI information failure univariate " + suffix)) {
        passed = false;
    }
    if (!testForceInformationFailure<Scalar>(mixed, true, 0,
                                             "AI information failure within-family " + suffix)) {
        passed = false;
    }
    if (!testForceInformationFailureBivariate<Scalar>(
            bivariateMixed, 0, "AI information failure bivariate " + suffix)) {
        passed = false;
    }
    if (!testInformationPreset<Scalar>(mixed, false,
                                       "information preset univariate " + suffix)) {
        passed = false;
    }
    if (!testInformationPreset<Scalar>(mixed, true,
                                       "information preset within-family " + suffix)) {
        passed = false;
    }
#ifndef _WIN32
    if (!testFatalInformationUpdate<Scalar>(mixed, false,
                                            "fatal Fisher information univariate " + suffix)) {
        passed = false;
    }
    if (!testFatalInformationUpdate<Scalar>(mixed, true,
                                            "fatal Fisher information within-family " + suffix)) {
        passed = false;
    }
    if (!testFatalInformationUpdateBivariate<Scalar>(
            bivariateMixed, "fatal Fisher information bivariate " + suffix)) {
        passed = false;
    }
    if (!testFatalAiFailure<Scalar>(mixed, false,
                                    "fatal AI information univariate " + suffix)) {
        passed = false;
    }
    if (!testFatalAiFailure<Scalar>(mixed, true,
                                    "fatal AI information within-family " + suffix)) {
        passed = false;
    }
    if (!testFatalAiFailureBivariate<Scalar>(
            bivariateMixed, "fatal AI information bivariate " + suffix)) {
        passed = false;
    }
    if (!testFatalSingularVariance<Scalar>("fatal singular V " + suffix)) {
        passed = false;
    }
    if (!testFatalConstrainedRun<Scalar>(constraint, false,
                                         "fatal constrained univariate " + suffix)) {
        passed = false;
    }
    if (!testFatalConstrainedRun<Scalar>(constraint, true,
                                         "fatal constrained within-family " + suffix)) {
        passed = false;
    }
    if (!testFatalConstrainedRunBivariate<Scalar>(
            bivariateHalfConstraint, "fatal constrained bivariate " + suffix)) {
        passed = false;
    }
    if (!testFatalNoConvergence<Scalar>(mixed, false,
                                        "fatal non-convergence univariate " + suffix)) {
        passed = false;
    }
    if (!testFatalNoConvergence<Scalar>(mixed, true,
                                        "fatal non-convergence within-family " + suffix)) {
        passed = false;
    }
    if (!testFatalNoConvergenceBivariate<Scalar>(
            bivariateMixed, "fatal non-convergence bivariate " + suffix)) {
        passed = false;
    }
#endif
    return passed;
}

} // namespace

int main() {
    bool passed = true;
    if (!runAll<float>("float")) {
        std::cerr << "float optimizer edge checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<double>("double")) {
        std::cerr << "double optimizer edge checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
