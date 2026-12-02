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
double toleranceFor() {
    return std::is_same<Scalar, double>::value ? 1e-8 : 1e-4;
}

bool expectComponentsClose(const std::vector<Eigen::MatrixXd>& actual,
                           const std::vector<Eigen::MatrixXd>& expected,
                           double tolerance, const char* label) {
    if (actual.size() != expected.size()) {
        std::cerr << label << ": component count mismatch" << std::endl;
        return false;
    }
    for (size_t i = 0; i < actual.size(); i++) {
        if (!expectClose(actual[i], expected[i], tolerance, label)) return false;
    }
    return true;
}

bool expectComponentsExact(const std::vector<Eigen::MatrixXd>& actual,
                           const std::vector<Eigen::MatrixXd>& expected,
                           const char* label) {
    if (actual.size() != expected.size()) {
        std::cerr << label << ": component count mismatch" << std::endl;
        return false;
    }
    for (size_t i = 0; i < actual.size(); i++) {
        if (!expectExact(actual[i], expected[i], label)) return false;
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
    std::vector<Eigen::MatrixXd> components;
    std::vector<std::string> names;
    Eigen::MatrixXd covariates;
    Eigen::VectorXd phenotype;
};

Eigen::MatrixXd blockMatrix(const Eigen::MatrixXd& trait1,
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
Fixture makeFixture(bool twoGeneticComponents, const Eigen::VectorXd& phenotype) {
    const Eigen::MatrixXd genetic1Trait1 = (Eigen::MatrixXd(3, 3) << 0.9, 0.2, 0.1,
                                            0.2, 1.1, 0.3,
                                            0.1, 0.3, 1.0)
                                               .finished();
    const Eigen::MatrixXd genetic1Trait2 = (Eigen::MatrixXd(3, 3) << 1.0, 0.1, 0.0,
                                            0.1, 0.8, 0.2,
                                            0.0, 0.2, 1.2)
                                               .finished();
    const Eigen::MatrixXd genetic1Cross = (Eigen::MatrixXd(3, 3) << 0.2, 0.05, 0.0,
                                           0.0, 0.25, 0.05,
                                           0.05, 0.0, 0.3)
                                              .finished();
    const Eigen::MatrixXd genetic2Trait1 = (Eigen::MatrixXd(3, 3) << 1.2, 0.15, 0.05,
                                            0.15, 0.9, 0.1,
                                            0.05, 0.1, 1.1)
                                               .finished();
    const Eigen::MatrixXd genetic2Trait2 = (Eigen::MatrixXd(3, 3) << 0.8, 0.05, 0.1,
                                            0.05, 1.2, 0.0,
                                            0.1, 0.0, 0.9)
                                               .finished();
    const Eigen::MatrixXd genetic2Cross = (Eigen::MatrixXd(3, 3) << 0.1, 0.2, 0.0,
                                           0.05, 0.1, 0.15,
                                           0.2, 0.0, 0.1)
                                              .finished();
    const Eigen::MatrixXd identity = Eigen::MatrixXd::Identity(3, 3);

    Fixture fixture;
    fixture.components.push_back(blockMatrix(genetic1Trait1,
                                             Eigen::MatrixXd::Zero(3, 3), Eigen::MatrixXd::Zero(3, 3)));
    fixture.components.push_back(blockMatrix(Eigen::MatrixXd::Zero(3, 3),
                                             genetic1Trait2, Eigen::MatrixXd::Zero(3, 3)));
    fixture.components.push_back(blockMatrix(Eigen::MatrixXd::Zero(3, 3),
                                             Eigen::MatrixXd::Zero(3, 3), genetic1Cross));
    if (twoGeneticComponents) {
        fixture.components.push_back(blockMatrix(genetic2Trait1,
                                                 Eigen::MatrixXd::Zero(3, 3), Eigen::MatrixXd::Zero(3, 3)));
        fixture.components.push_back(blockMatrix(Eigen::MatrixXd::Zero(3, 3),
                                                 genetic2Trait2, Eigen::MatrixXd::Zero(3, 3)));
        fixture.components.push_back(blockMatrix(Eigen::MatrixXd::Zero(3, 3),
                                                 Eigen::MatrixXd::Zero(3, 3), genetic2Cross));
    }
    fixture.components.push_back(blockMatrix(identity,
                                             Eigen::MatrixXd::Zero(3, 3), Eigen::MatrixXd::Zero(3, 3)));
    fixture.components.push_back(blockMatrix(Eigen::MatrixXd::Zero(3, 3),
                                             identity, Eigen::MatrixXd::Zero(3, 3)));
    fixture.components.push_back(blockMatrix(Eigen::MatrixXd::Zero(3, 3),
                                             Eigen::MatrixXd::Zero(3, 3), identity));

    if (twoGeneticComponents) {
        fixture.names = {"V(G1)_tr1", "V(G1)_tr2", "C(G1)_tr12",
                         "V(G2)_tr1", "V(G2)_tr2", "C(G2)_tr12",
                         "V(e)_tr1", "V(e)_tr2", "C(e)_tr12"};
    } else {
        fixture.names = {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12",
                         "V(e)_tr1", "V(e)_tr2", "C(e)_tr12"};
    }
    fixture.covariates = Eigen::MatrixXd::Ones(6, 1);
    fixture.phenotype = phenotype;
    return fixture;
}

double trait1PhenotypicVariance(const Eigen::VectorXd& phenotype) {
    const Eigen::VectorXd trait1 = phenotype.head(3);
    const Eigen::VectorXd centered = trait1.array() - trait1.mean();
    return centered.squaredNorm() / (trait1.size() - 1.0);
}

template <typename Scalar>
REMLFixedCorrelation::Components<Scalar> castComponents(
    const std::vector<Eigen::MatrixXd>& components) {
    REMLFixedCorrelation::Components<Scalar> result(components.size());
    for (size_t i = 0; i < components.size(); i++) {
        result[i] = components[i].template cast<Scalar>().sparseView();
    }
    return result;
}

template <typename Scalar>
std::vector<Eigen::MatrixXd> denseComponents(
    const REMLFixedCorrelation::Components<Scalar>& components) {
    std::vector<Eigen::MatrixXd> result(components.size());
    for (size_t i = 0; i < components.size(); i++) {
        result[i] = components[i].toDense().template cast<double>();
    }
    return result;
}

// Rebuilds the two trait components of every fixed correlation from the
// original components, exactly as the fixed-correlation update does.
std::vector<Eigen::MatrixXd> updateComponents(
    const std::vector<Eigen::MatrixXd>& original,
    const BivariateREML::CorrelationLayout& originalLayout,
    const BivariateREML::CorrelationLayout& reducedLayout,
    const Eigen::VectorXd& variance,
    const std::vector<double>& fixedValues) {
    std::vector<Eigen::MatrixXd> updated(original);
    for (int i = 0; i < static_cast<int>(fixedValues.size()); i++) {
        const double g1 = variance[reducedLayout.trait1[i]];
        const double g2 = variance[reducedLayout.trait2[i]];
        updated[originalLayout.trait1[i]] = original[originalLayout.trait1[i]] + original[originalLayout.covariance[i]] * (0.5 * fixedValues[i] * std::sqrt(g2 / g1));
        updated[originalLayout.trait2[i]] = original[originalLayout.trait2[i]] + original[originalLayout.covariance[i]] * (0.5 * fixedValues[i] * std::sqrt(g1 / g2));
    }
    return updated;
}

// The 2x2 correlation constraint: bend the eigenvalues that are not
// positive, rescale to the original mean, and rebuild the matrix. Only the
// terminal residual covariance survives in the reduced layout.
void constrainCorrelationOracle(const BivariateREML::CorrelationLayout& layout,
                                Eigen::VectorXd& variance, double diagonalScale) {
    const auto covarianceCount = static_cast<int>(layout.covariance.size());
    const int offset = static_cast<int>(layout.trait1.size()) - covarianceCount;
    for (int cPos = covarianceCount - 1; cPos >= 0; cPos--) {
        const int vPos = cPos + offset;
        const double variance1 = variance[layout.trait1[vPos]];
        const double variance2 = variance[layout.trait2[vPos]];
        const double covariance = variance[layout.covariance[cPos]];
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
        const double weight = sum * sum / diagonalScale + 1.0;
        if (small < 0.0) small = magnitude * (sum - small) * (sum - small) / weight;
        if (large < 0.0) large = magnitude * (sum - large) * (sum - large) / weight;
        const double updatedMean = 0.5 * (small + large);
        small *= mean / updatedMean;
        large *= mean / updatedMean;

        const double angle = 0.5 * std::atan2(2.0 * covariance, variance1 - variance2);
        const double cosine = std::cos(angle);
        const double sine = std::sin(angle);
        variance[layout.trait1[vPos]] =
            large * cosine * cosine + small * sine * sine;
        variance[layout.trait2[vPos]] =
            large * sine * sine + small * cosine * cosine;
        variance[layout.covariance[cPos]] =
            cosine * sine * (large - small);
    }
}

struct OracleResult {
    std::vector<Eigen::MatrixXd> components;
    Eigen::MatrixXd inverseV;
    Eigen::MatrixXd projection;
    double logLikelihood = 0.0;
};

Eigen::MatrixXd buildV(const std::vector<Eigen::MatrixXd>& components,
                       const std::vector<int>& indices,
                       const Eigen::VectorXd& variance) {
    const auto sampleCount = static_cast<int>(components[0].rows());
    Eigen::MatrixXd covarianceMatrix = Eigen::MatrixXd::Zero(sampleCount, sampleCount);
    for (int i = 0; i < static_cast<int>(indices.size()); i++) {
        covarianceMatrix += variance[i] * components[indices[i]];
    }
    return covarianceMatrix;
}

void evaluateState(const Eigen::MatrixXd& covarianceMatrix, const Eigen::MatrixXd& covariates,
                   const Eigen::VectorXd& phenotype, OracleResult& result) {
    result.inverseV = covarianceMatrix.inverse();
    const double logdetV = covarianceMatrix.ldlt().vectorD().array().log().sum();
    const Eigen::MatrixXd inverseVX = result.inverseV * covariates;
    const Eigen::MatrixXd XtViX = covariates.transpose() * inverseVX;
    const Eigen::MatrixXd inverseXtVX = XtViX.inverse();
    const double logdetX = XtViX.ldlt().vectorD().array().log().sum();
    result.projection = result.inverseV - inverseVX * inverseXtVX * inverseVX.transpose();
    const Eigen::VectorXd Py = result.projection * phenotype;
    result.logLikelihood = -0.5 * (logdetX + logdetV + (phenotype.transpose() * Py)(0, 0));
}

// One or more EM iterations from the reduced initial variance. Components are
// rebuilt from the original sparse components before every covarianceMatrix build.
OracleResult simulate(const Fixture& fixture,
                      const BivariateREML::CorrelationLayout& originalLayout,
                      const BivariateREML::CorrelationLayout& reducedLayout,
                      const std::vector<int>& reducedIndices,
                      const std::vector<double>& fixedValues,
                      const Eigen::VectorXd& initialVariance, int iterations,
                      bool correlationConstraint, double diagonalScale) {
    const auto sampleCount = static_cast<int>(fixture.phenotype.size());
    Eigen::VectorXd variance = initialVariance;
    std::vector<Eigen::MatrixXd> working = fixture.components;
    OracleResult result;

    for (int iteration = 0; iteration < iterations; iteration++) {
        working = updateComponents(fixture.components, originalLayout,
                                   reducedLayout, variance, fixedValues);
        const Eigen::MatrixXd covarianceMatrix = buildV(working, reducedIndices, variance);
        evaluateState(covarianceMatrix, fixture.covariates, fixture.phenotype, result);

        Eigen::VectorXd updated(variance.size());
        for (int i = 0; i < static_cast<int>(reducedIndices.size()); i++) {
            const Eigen::MatrixXd& component = working[reducedIndices[i]];
            const double trace = (result.projection * component).trace();
            const double score =
                (result.projection * fixture.phenotype).dot(component * (result.projection * fixture.phenotype));
            updated[i] = variance[i] - variance[i] * variance[i] * (trace - score) / sampleCount;
        }
        variance = updated;
        if (correlationConstraint) {
            constrainCorrelationOracle(reducedLayout, variance, diagonalScale);
        }
    }
    result.components = working;
    return result;
}

Eigen::VectorXd absoluteOrTenth(const Eigen::VectorXd& previous,
                                const std::vector<int>& indices) {
    Eigen::VectorXd variance(indices.size());
    for (int i = 0; i < static_cast<int>(indices.size()); i++) {
        variance[i] = std::fabs(previous[indices[i]]);
        if (variance[i] < 1.0e-30) variance[i] = 0.1;
    }
    return variance;
}

template <typename Scalar>
bool testSingleGeneticComponent() {
    const Eigen::VectorXd phenotype = (Eigen::VectorXd(6) << 0.8, -1.1, 0.4, 1.6, -0.3, 0.9).finished();
    const Fixture fixture = makeFixture(false, phenotype);
    const BivariateREML::CorrelationLayout originalLayout{{0, 3}, {1, 4}, {2, 5}};
    const BivariateREML::CorrelationLayout reducedLayout{{0, 2}, {1, 3}, {4}};
    const std::vector<int> componentIndices = {0, 1, 2, 3, 4, 5};
    const std::vector<int> reducedIndices = {0, 1, 3, 4, 5};
    const Eigen::VectorXd previousVariance = (Eigen::VectorXd(6) << 0.6, -0.5, 0.15, -0.4, 1.0e-40, 0.05).finished();
    std::vector<double> fixedValues = {0.5};
    const Eigen::VectorXd initialVariance =
        absoluteOrTenth(previousVariance, reducedIndices);
    const double tolerance = toleranceFor<Scalar>();

    const OracleResult oracle = simulate(
        fixture, originalLayout, reducedLayout, reducedIndices, fixedValues,
        initialVariance, 1, false, 0.01);

    // covarianceMatrix must be built after the fixed-correlation components are rewritten;
    // using the original components changes the likelihood.
    OracleResult staleComponentsOracle;
    evaluateState(buildV(fixture.components, reducedIndices, initialVariance),
                  fixture.covariates, fixture.phenotype, staleComponentsOracle);
    if (!check(std::fabs(staleComponentsOracle.logLikelihood - oracle.logLikelihood) > 1e-6,
               "fixture cannot distinguish the updated components")) {
        return false;
    }

    // A raw signed value and a raw below-threshold value both change covarianceMatrix; the
    // fixed-correlation start must use the absolute value and 0.1 instead.
    Eigen::VectorXd rawSign = initialVariance;
    rawSign[2] = previousVariance[3];
    const OracleResult rawSignOracle = simulate(
        fixture, originalLayout, reducedLayout, reducedIndices, fixedValues,
        rawSign, 1, false, 0.01);
    Eigen::VectorXd rawTiny = initialVariance;
    rawTiny[3] = previousVariance[4];
    const OracleResult rawTinyOracle = simulate(
        fixture, originalLayout, reducedLayout, reducedIndices, fixedValues,
        rawTiny, 1, false, 0.01);
    if (!check(std::fabs(rawSignOracle.logLikelihood - oracle.logLikelihood) > 1e-6,
               "fixture cannot distinguish the absolute initial variance")) {
        return false;
    }
    if (!check(std::fabs(rawTinyOracle.logLikelihood - oracle.logLikelihood) > 1e-6,
               "fixture cannot distinguish the 0.1 initial variance")) {
        return false;
    }

    REMLFixedCorrelation::Components<Scalar> components =
        castComponents<Scalar>(fixture.components);
    REMLFixedCorrelation::Components<Scalar> originalComponents = components;
    const std::vector<Eigen::MatrixXd> originalSnapshot =
        denseComponents(components);
    const REMLFixedCorrelation::Vector<Scalar> previous =
        previousVariance.template cast<Scalar>();
    const REMLFixedCorrelation::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLFixedCorrelation::Vector<Scalar> phenotypes =
        phenotype.template cast<Scalar>();
    REMLFixedCorrelation::Matrix<Scalar> inverseV;
    REMLFixedCorrelation::Matrix<Scalar> projection;
    int vInverseMethod = 0;

    REMLOptimizer::UnivariateOptions options;
    options.method = 0;
    options.maxIterations = 1;
    options.allowConstrainedRun = true;
    options.informationNotInvertible = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    const REMLFixedCorrelation::Input<Scalar> input{
        fixedValues, originalLayout, componentIndices, previous, components,
        originalComponents, covariates, phenotypes, fixture.names,
        trait1PhenotypicVariance(phenotype), true, false, true, vInverseMethod};
    REMLFixedCorrelation::Result result;
    std::string console;
    {
        CoutCapture capture;
        result = REMLFixedCorrelation::evaluate(input, options, inverseV, projection);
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
    if (!check(fixedValues.size() == 1 && fixedValues[0] == 0.5,
               "single fixed correlation changed")) return false;
    if (!check(result.method == 2,
               "one-iteration fixed correlation did not leave the EM warm-up")) {
        return false;
    }
    if (!check(vInverseMethod == 0,
               "single fixed correlation changed the V inversion method")) {
        return false;
    }
    if (!check(result.informationNotInvertible,
               "fixed correlation cleared the inherited information state")) {
        return false;
    }
    if (!expectClose(inverseV, oracle.inverseV, tolerance,
                     "single fixed-correlation inverse V")) return false;
    if (!expectClose(projection, oracle.projection, tolerance,
                     "single fixed-correlation projection")) return false;
    if (!expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                      "single fixed-correlation log likelihood")) return false;
    if (!expectComponentsClose(denseComponents(components), oracle.components,
                               tolerance,
                               "single fixed-correlation updated components")) {
        return false;
    }
    if (!expectComponentsExact(denseComponents(originalComponents), originalSnapshot,
                               "single fixed-correlation changed the saved components")) {
        return false;
    }

    // A second identical call rebuilds from the saved components instead of
    // adding another fixed-correlation update on top of the first.
    REMLFixedCorrelation::Components<Scalar> accumulated = components;
    REMLFixedCorrelation::Matrix<Scalar> secondInverseV;
    REMLFixedCorrelation::Matrix<Scalar> secondProjection;
    int secondInverseMethod = 0;
    const REMLFixedCorrelation::Input<Scalar> secondInput{
        fixedValues, originalLayout, componentIndices, previous, accumulated,
        originalComponents, covariates, phenotypes, fixture.names,
        trait1PhenotypicVariance(phenotype), true, false, true,
        secondInverseMethod};
    REMLFixedCorrelation::Result secondResult;
    {
        CoutCapture capture;
        secondResult = REMLFixedCorrelation::evaluate(
            secondInput, options, secondInverseV, secondProjection);
    }
    if (!expectDouble(secondResult.logLikelihood, result.logLikelihood, tolerance,
                      "second fixed-correlation call changed the likelihood")) {
        return false;
    }
    if (!expectClose(secondInverseV, oracle.inverseV, tolerance,
                     "second fixed-correlation call accumulated inverse V")) {
        return false;
    }
    if (!expectClose(secondProjection, oracle.projection, tolerance,
                     "second fixed-correlation call accumulated projection")) {
        return false;
    }
    if (!expectComponentsClose(denseComponents(accumulated), oracle.components,
                               tolerance,
                               "second fixed-correlation call accumulated components")) {
        return false;
    }
    return expectComponentsExact(denseComponents(originalComponents),
                                 originalSnapshot,
                                 "second fixed-correlation call changed the saved components");
}

template <typename Scalar>
bool testTwoGeneticComponentsTruncate() {
    const Eigen::VectorXd phenotype = (Eigen::VectorXd(6) << 0.8, -1.1, 0.4, 1.6, -0.3, 0.9).finished();
    const Fixture fixture = makeFixture(true, phenotype);
    const BivariateREML::CorrelationLayout originalLayout{{0, 3, 6}, {1, 4, 7}, {2, 5, 8}};
    const BivariateREML::CorrelationLayout reducedLayout{{0, 2, 4}, {1, 3, 5}, {6}};
    const std::vector<int> componentIndices = {0, 1, 2, 3, 4, 5, 6, 7, 8};
    const std::vector<int> reducedIndices = {0, 1, 3, 4, 6, 7, 8};
    const Eigen::VectorXd previousVariance = (Eigen::VectorXd(9) << 0.9, -0.7, 0.2, 0.5, 0.6, -0.15, 2.0e-40, 0.35, 0.04).finished();
    std::vector<double> fixedValues = {0.5, -0.4, 0.9};
    const Eigen::VectorXd initialVariance =
        absoluteOrTenth(previousVariance, reducedIndices);
    const double tolerance = toleranceFor<Scalar>();

    const std::vector<double> retainedValues(fixedValues.begin(),
                                             fixedValues.begin() + 2);
    const OracleResult oracle = simulate(
        fixture, originalLayout, reducedLayout, reducedIndices, retainedValues,
        initialVariance, 1, false, 0.01);
    const OracleResult firstOnly = simulate(
        fixture, originalLayout, reducedLayout, reducedIndices,
        std::vector<double>(1, fixedValues[0]), initialVariance, 1, false, 0.01);
    if (!check(std::fabs(firstOnly.logLikelihood - oracle.logLikelihood) > 1e-6,
               "fixture cannot distinguish the second fixed correlation")) {
        return false;
    }
    Eigen::VectorXd rawTiny = initialVariance;
    rawTiny[4] = previousVariance[6];
    const OracleResult rawTinyOracle = simulate(
        fixture, originalLayout, reducedLayout, reducedIndices, retainedValues,
        rawTiny, 1, false, 0.01);
    if (!check(std::fabs(rawTinyOracle.logLikelihood - oracle.logLikelihood) > 1e-6,
               "fixture cannot distinguish the two-component 0.1 start")) {
        return false;
    }

    REMLFixedCorrelation::Components<Scalar> components =
        castComponents<Scalar>(fixture.components);
    REMLFixedCorrelation::Components<Scalar> originalComponents = components;
    const std::vector<Eigen::MatrixXd> originalSnapshot =
        denseComponents(components);
    const REMLFixedCorrelation::Vector<Scalar> previous =
        previousVariance.template cast<Scalar>();
    const REMLFixedCorrelation::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLFixedCorrelation::Vector<Scalar> phenotypes =
        phenotype.template cast<Scalar>();
    REMLFixedCorrelation::Matrix<Scalar> inverseV;
    REMLFixedCorrelation::Matrix<Scalar> projection;
    int vInverseMethod = 0;

    REMLOptimizer::UnivariateOptions options;
    options.method = 1;
    options.maxIterations = 1;
    options.allowConstrainedRun = true;
    options.informationNotInvertible = false;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    const REMLFixedCorrelation::Input<Scalar> input{
        fixedValues, originalLayout, componentIndices, previous, components,
        originalComponents, covariates, phenotypes, fixture.names,
        trait1PhenotypicVariance(phenotype), true, false, true, vInverseMethod};
    REMLFixedCorrelation::Result result;
    std::string console;
    {
        CoutCapture capture;
        result = REMLFixedCorrelation::evaluate(input, options, inverseV, projection);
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
    if (!check(fixedValues.size() == 2 && fixedValues[0] == 0.5 && fixedValues[1] == -0.4,
               "caller-visible fixed correlations were not truncated")) {
        return false;
    }
    if (!check(result.method == 2,
               "two-component fixed correlation did not leave the EM warm-up")) {
        return false;
    }
    if (!check(vInverseMethod == 0,
               "two-component fixed correlation changed the V inversion method")) {
        return false;
    }
    if (!check(!result.informationNotInvertible,
               "two-component fixed correlation invented an information failure")) {
        return false;
    }
    if (!expectClose(inverseV, oracle.inverseV, tolerance,
                     "two-component fixed-correlation inverse V")) return false;
    if (!expectClose(projection, oracle.projection, tolerance,
                     "two-component fixed-correlation projection")) return false;
    if (!expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                      "two-component fixed-correlation log likelihood")) return false;
    if (!expectComponentsClose(denseComponents(components), oracle.components,
                               tolerance,
                               "two-component updated components")) return false;
    return expectComponentsExact(denseComponents(originalComponents),
                                 originalSnapshot,
                                 "two-component fixed correlation changed the saved components");
}

template <typename Scalar>
bool testCorrelationConstraintWithNoConstraint() {
    const Eigen::VectorXd phenotype = (Eigen::VectorXd(6) << 0.5106, 1.5066, -1.0004, 0.4120, 1.9531, 0.5376).finished();
    const Fixture fixture = makeFixture(false, phenotype);
    const BivariateREML::CorrelationLayout originalLayout{{0, 3}, {1, 4}, {2, 5}};
    const BivariateREML::CorrelationLayout reducedLayout{{0, 2}, {1, 3}, {4}};
    const std::vector<int> componentIndices = {0, 1, 2, 3, 4, 5};
    const std::vector<int> reducedIndices = {0, 1, 3, 4, 5};
    const Eigen::VectorXd previousVariance = (Eigen::VectorXd(6) << 1.2556, 0.5180, -0.1189, 0.2197, 0.0746, 0.1198).finished();
    std::vector<double> fixedValues = {0.5};
    const Eigen::VectorXd initialVariance =
        absoluteOrTenth(previousVariance, reducedIndices);
    const double tolerance = toleranceFor<Scalar>();

    const OracleResult constrained = simulate(
        fixture, originalLayout, reducedLayout, reducedIndices, fixedValues,
        initialVariance, 2, true, 0.01);
    const OracleResult unconstrained = simulate(
        fixture, originalLayout, reducedLayout, reducedIndices, fixedValues,
        initialVariance, 2, false, 0.01);
    if (!check(std::fabs(constrained.logLikelihood - unconstrained.logLikelihood) > 1e-3,
               "fixture correlation constraint does not change the likelihood")) {
        return false;
    }

    REMLFixedCorrelation::Components<Scalar> components =
        castComponents<Scalar>(fixture.components);
    REMLFixedCorrelation::Components<Scalar> originalComponents = components;
    const std::vector<Eigen::MatrixXd> originalSnapshot =
        denseComponents(components);
    const REMLFixedCorrelation::Vector<Scalar> previous =
        previousVariance.template cast<Scalar>();
    const REMLFixedCorrelation::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLFixedCorrelation::Vector<Scalar> phenotypes =
        phenotype.template cast<Scalar>();
    REMLFixedCorrelation::Matrix<Scalar> inverseV;
    REMLFixedCorrelation::Matrix<Scalar> projection;
    int vInverseMethod = 0;

    REMLOptimizer::UnivariateOptions options;
    options.method = 2;
    options.maxIterations = 2;
    options.forceConverge = true;
    options.allowConstrainedRun = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    const REMLFixedCorrelation::Input<Scalar> input{
        fixedValues, originalLayout, componentIndices, previous, components,
        originalComponents, covariates, phenotypes, fixture.names,
        trait1PhenotypicVariance(phenotype), true, false, false, vInverseMethod};
    REMLFixedCorrelation::Result result;
    {
        CoutCapture capture;
        result = REMLFixedCorrelation::evaluate(input, options, inverseV, projection);
    }

    if (!check(result.method == 2,
               "constrained fixed correlation did not keep the EM method")) {
        return false;
    }
    if (!check(vInverseMethod == 0,
               "constrained fixed correlation changed the V inversion method")) {
        return false;
    }
    if (!check(!result.informationNotInvertible,
               "constrained fixed correlation invented an information failure")) {
        return false;
    }
    if (!expectClose(inverseV, constrained.inverseV, tolerance,
                     "noConstraint did not preserve the correlation constraint")) {
        return false;
    }
    if (!expectClose(projection, constrained.projection, tolerance,
                     "noConstraint projection skipped the correlation constraint")) {
        return false;
    }
    if (!expectDouble(result.logLikelihood, constrained.logLikelihood, tolerance,
                      "noConstraint likelihood skipped the correlation constraint")) {
        return false;
    }
    if (!expectComponentsClose(denseComponents(components), constrained.components,
                               tolerance,
                               "noConstraint did not rebuild the constrained components")) {
        return false;
    }
    if (!check(std::fabs(result.logLikelihood - unconstrained.logLikelihood) > 1e-3,
               "fixed-correlation result could not distinguish the constraints")) {
        return false;
    }
    return expectComponentsExact(denseComponents(originalComponents),
                                 originalSnapshot,
                                 "constrained fixed correlation changed the saved components");
}

} // namespace

int main() {
    bool success = true;
    success = testSingleGeneticComponent<float>() && success;
    success = testSingleGeneticComponent<double>() && success;
    success = testTwoGeneticComponentsTruncate<float>() && success;
    success = testTwoGeneticComponentsTruncate<double>() && success;
    success = testCorrelationConstraintWithNoConstraint<float>() && success;
    success = testCorrelationConstraintWithNoConstraint<double>() && success;
    if (!success) {
        std::cerr << "analysis.reml_fixed_correlation failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_fixed_correlation passed" << std::endl;
    return 0;
}
