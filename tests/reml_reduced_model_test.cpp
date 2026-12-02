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
    std::vector<Eigen::MatrixXd> components;
    std::vector<int> fullIndices;
    std::vector<int> reducedIndices;
    std::vector<std::string> names;
    Eigen::MatrixXd covariates;
    Eigen::VectorXd phenotype;
};

// Seven stored components with two unused decoys; the full and reduced index
// lists are both non-contiguous so every lookup by component index is visible.
Fixture makeFixture() {
    const int sampleCount = 5;
    Fixture fixture;
    fixture.components.resize(7);
    fixture.components[0] = 0.5 * Eigen::MatrixXd::Identity(sampleCount, sampleCount);
    fixture.components[1] = (Eigen::MatrixXd(sampleCount, sampleCount) << 1.0, 0.2, 0.1, 0.0, 0.0,
                             0.2, 1.1, 0.3, 0.1, 0.0,
                             0.1, 0.3, 0.9, 0.2, 0.1,
                             0.0, 0.1, 0.2, 1.2, 0.2,
                             0.0, 0.0, 0.1, 0.2, 1.0)
                                .finished();
    fixture.components[2] = 0.25 * Eigen::MatrixXd::Identity(sampleCount, sampleCount);
    fixture.components[3] = (Eigen::MatrixXd(sampleCount, sampleCount) << 1.3, 0.1, 0.0, 0.2, 0.05,
                             0.1, 0.8, 0.2, 0.0, 0.1,
                             0.0, 0.2, 1.4, 0.1, 0.0,
                             0.2, 0.0, 0.1, 0.7, 0.1,
                             0.05, 0.1, 0.0, 0.1, 1.2)
                                .finished();
    fixture.components[4] = (Eigen::MatrixXd(sampleCount, sampleCount) << 0.9, 0.05, 0.0, 0.0, 0.0,
                             0.05, 1.0, 0.05, 0.0, 0.0,
                             0.0, 0.05, 0.9, 0.05, 0.0,
                             0.0, 0.0, 0.05, 1.1, 0.05,
                             0.0, 0.0, 0.0, 0.05, 1.0)
                                .finished();
    fixture.components[5] = 0.75 * Eigen::MatrixXd::Identity(sampleCount, sampleCount);
    fixture.components[6] = (Eigen::MatrixXd(sampleCount, sampleCount) << 1.1, 0.05, 0.0, 0.0, 0.0,
                             0.05, 1.0, 0.05, 0.0, 0.0,
                             0.0, 0.05, 1.2, 0.05, 0.0,
                             0.0, 0.0, 0.05, 1.0, 0.05,
                             0.0, 0.0, 0.0, 0.05, 1.3)
                                .finished();
    fixture.fullIndices = {1, 3, 4, 6};
    fixture.reducedIndices = {3, 6};
    fixture.names = {"decoy0", "V(G1)", "decoy2", "V(G2)", "V(G3)", "decoy5",
                     "V(e)"};
    fixture.covariates = Eigen::MatrixXd::Ones(sampleCount, 1);
    fixture.phenotype = (Eigen::VectorXd(sampleCount) << 0.8, -1.1, 0.4, 1.6, -0.3).finished();
    return fixture;
}

double phenotypicVariance(const Eigen::VectorXd& phenotype) {
    const Eigen::VectorXd centered = phenotype.array() - phenotype.mean();
    return centered.squaredNorm() / (phenotype.size() - 1.0);
}

struct Oracle {
    Eigen::VectorXd variance;
    Eigen::MatrixXd inverseV;
    Eigen::MatrixXd inverseVX;
    Eigen::MatrixXd inverseXtVX;
    Eigen::MatrixXd projection;
    Eigen::VectorXd Py;
    double logLikelihood = 0.0;
};

// Independent restatement of the equal-variance start, covarianceMatrix, its inverse and log
// determinant, P and its determinant, Py, and the restricted log likelihood.
Oracle buildOracle(const Fixture& fixture, const std::vector<int>& indices,
                   double phenotypicVarianceValue) {
    const auto sampleCount = static_cast<int>(fixture.phenotype.size());
    const auto componentCount = static_cast<int>(indices.size());
    Oracle oracle;
    oracle.variance =
        Eigen::VectorXd::Constant(componentCount,
                                  phenotypicVarianceValue / componentCount);

    Eigen::MatrixXd covarianceMatrix = Eigen::MatrixXd::Zero(sampleCount, sampleCount);
    for (int i = 0; i < componentCount; i++) {
        covarianceMatrix += oracle.variance[i] * fixture.components[indices[i]];
    }
    oracle.inverseV = covarianceMatrix.inverse();
    const double logdetV = covarianceMatrix.ldlt().vectorD().array().log().sum();
    oracle.inverseVX = oracle.inverseV * fixture.covariates;
    const Eigen::MatrixXd XtViX =
        fixture.covariates.transpose() * oracle.inverseVX;
    const double logdetX = XtViX.ldlt().vectorD().array().log().sum();
    oracle.inverseXtVX = XtViX.inverse();
    oracle.projection = oracle.inverseV - oracle.inverseVX * oracle.inverseXtVX * oracle.inverseVX.transpose();
    oracle.Py = oracle.projection * fixture.phenotype;
    oracle.logLikelihood = -0.5 * (logdetX + logdetV + (fixture.phenotype.transpose() * oracle.Py)(0, 0));
    return oracle;
}

// One EM step from the initial state, used to show that the fixed-variance
// run leaves the externally visible state at the initial variance.
Eigen::VectorXd expectationMaximizationUpdate(const Fixture& fixture,
                                              const std::vector<int>& indices,
                                              const Oracle& initial) {
    const auto sampleCount = static_cast<int>(fixture.phenotype.size());
    Eigen::VectorXd updated = initial.variance;
    for (int i = 0; i < static_cast<int>(indices.size()); i++) {
        const Eigen::MatrixXd& component = fixture.components[indices[i]];
        const double trace = (initial.projection * component).trace();
        const double score =
            (initial.Py.transpose() * component * initial.Py)(0, 0);
        updated[i] -= initial.variance[i] * initial.variance[i] * (trace - score) / sampleCount;
    }
    return updated;
}

Oracle buildOracle(const Fixture& fixture, const std::vector<int>& indices,
                   const Eigen::VectorXd& variance) {
    const auto sampleCount = static_cast<int>(fixture.phenotype.size());
    const auto componentCount = static_cast<int>(indices.size());
    Oracle oracle;
    oracle.variance = variance;

    Eigen::MatrixXd covarianceMatrix = Eigen::MatrixXd::Zero(sampleCount, sampleCount);
    for (int i = 0; i < componentCount; i++) {
        covarianceMatrix += oracle.variance[i] * fixture.components[indices[i]];
    }
    oracle.inverseV = covarianceMatrix.inverse();
    const double logdetV = covarianceMatrix.ldlt().vectorD().array().log().sum();
    oracle.inverseVX = oracle.inverseV * fixture.covariates;
    const Eigen::MatrixXd XtViX =
        fixture.covariates.transpose() * oracle.inverseVX;
    const double logdetX = XtViX.ldlt().vectorD().array().log().sum();
    oracle.inverseXtVX = XtViX.inverse();
    oracle.projection = oracle.inverseV - oracle.inverseVX * oracle.inverseXtVX * oracle.inverseVX.transpose();
    oracle.Py = oracle.projection * fixture.phenotype;
    oracle.logLikelihood = -0.5 * (logdetX + logdetV + (fixture.phenotype.transpose() * oracle.Py)(0, 0));
    return oracle;
}

template <typename Scalar>
std::vector<REMLReducedModel::Matrix<Scalar>> castComponents(
    const std::vector<Eigen::MatrixXd>& components) {
    std::vector<REMLReducedModel::Matrix<Scalar>> result(components.size());
    for (size_t i = 0; i < components.size(); i++) {
        result[i] = components[i].template cast<Scalar>();
    }
    return result;
}

template <typename Scalar>
bool testSingleComponentEarlyReturn() {
    const Fixture fixture = makeFixture();
    const std::vector<REMLReducedModel::Matrix<Scalar>> components =
        castComponents<Scalar>(fixture.components);
    const REMLReducedModel::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLReducedModel::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();

    REMLReducedModel::Matrix<Scalar> inverseV(2, 2);
    REMLReducedModel::Matrix<Scalar> projection(2, 2);
    inverseV << static_cast<Scalar>(7.5), static_cast<Scalar>(-3.25),
        static_cast<Scalar>(0.5), static_cast<Scalar>(11.0);
    projection << static_cast<Scalar>(-2.0), static_cast<Scalar>(4.5),
        static_cast<Scalar>(1.25), static_cast<Scalar>(-0.75);
    const REMLReducedModel::Matrix<Scalar> inverseVSentinel = inverseV;
    const REMLReducedModel::Matrix<Scalar> projectionSentinel = projection;

    REMLOptimizer::UnivariateOptions options;
    options.method = 1;
    options.maxIterations = 7;
    options.fixedVariance = true;
    options.informationNotInvertible = true;

    const std::vector<int> full = {6};
    const std::vector<int> reduced = {6};
    const REMLReducedModel::Input<Scalar> input{
        components, full, reduced, covariates, phenotype, fixture.names,
        phenotypicVariance(fixture.phenotype), false};
    const REMLReducedModel::Result result =
        REMLReducedModel::evaluate(input, options, inverseV, projection);

    if (!check(result.logLikelihood == 0.0,
               "single-component full model did not return zero")) return false;
    if (!check(result.method == 1, "single-component full model changed method")) {
        return false;
    }
    if (!check(result.informationNotInvertible,
               "single-component full model cleared information state")) return false;
    if (!expectExact(inverseV, inverseVSentinel,
                     "single-component full model touched inverse V")) return false;
    return expectExact(projection, projectionSentinel,
                       "single-component full model touched projection");
}

template <typename Scalar>
bool testReducedOneStepEm() {
    const Fixture fixture = makeFixture();
    const double ySsq = phenotypicVariance(fixture.phenotype);
    const std::vector<int>& reduced = fixture.reducedIndices;
    const Oracle oracle = buildOracle(fixture, reduced, ySsq);
    const double tolerance = toleranceFor<Scalar>();

    const std::vector<int>& full = fixture.fullIndices;
    if (!check(reduced.size() != full.size(),
               "fixture does not distinguish reduced and full counts")) return false;
    const Oracle fullInitializationOracle =
        buildOracle(fixture, reduced, ySsq / full.size());
    const double scale = std::max(1.0, oracle.inverseV.norm());
    if (!check((oracle.inverseV - fullInitializationOracle.inverseV).norm() > 1e-3 * scale,
               "fixture cannot distinguish full-list initialization")) return false;

    const std::vector<REMLReducedModel::Matrix<Scalar>> components =
        castComponents<Scalar>(fixture.components);
    const REMLReducedModel::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLReducedModel::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    REMLReducedModel::Matrix<Scalar> inverseV;
    REMLReducedModel::Matrix<Scalar> projection;

    REMLOptimizer::UnivariateOptions options;
    options.method = 0;
    options.maxIterations = 1;
    options.allowConstrainedRun = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    const REMLReducedModel::Input<Scalar> input{
        components, full, reduced, covariates, phenotype, fixture.names, ySsq,
        false};
    REMLReducedModel::Result result;
    std::string console;
    {
        CoutCapture capture;
        result = REMLReducedModel::evaluate(input, options, inverseV, projection);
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

    if (!check(result.method == 2, "one-step reduced model did not leave method 2")) {
        return false;
    }
    if (!check(!result.informationNotInvertible,
               "one-step reduced model unexpectedly flagged information failure")) {
        return false;
    }
    if (!expectClose(inverseV, oracle.inverseV, tolerance,
                     "one-step reduced inverse V")) return false;
    if (!expectClose(projection, oracle.projection, tolerance,
                     "one-step reduced projection")) return false;
    return expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                        "one-step reduced log likelihood");
}

template <typename Scalar>
bool testFixedVarianceInheritance() {
    const Fixture fixture = makeFixture();
    const double ySsq = phenotypicVariance(fixture.phenotype);
    const std::vector<int> reduced = {1, 3, 6};
    const Oracle oracle = buildOracle(fixture, reduced, ySsq);
    const double tolerance = toleranceFor<Scalar>();

    const Eigen::VectorXd updatedVariance =
        expectationMaximizationUpdate(fixture, reduced, oracle);
    const Oracle updatedOracle =
        buildOracle(fixture, reduced, updatedVariance);
    if (!check(std::fabs(updatedOracle.logLikelihood - oracle.logLikelihood) > 1e-6,
               "fixture EM step does not move the likelihood")) return false;

    const std::vector<REMLReducedModel::Matrix<Scalar>> components =
        castComponents<Scalar>(fixture.components);
    const REMLReducedModel::Matrix<Scalar> covariates =
        fixture.covariates.template cast<Scalar>();
    const REMLReducedModel::Vector<Scalar> phenotype =
        fixture.phenotype.template cast<Scalar>();
    REMLReducedModel::Matrix<Scalar> inverseV;
    REMLReducedModel::Matrix<Scalar> projection;

    REMLOptimizer::UnivariateOptions options;
    options.method = 1;
    options.maxIterations = 1;
    options.fixedVariance = true;
    options.allowConstrainedRun = true;
    options.informationNotInvertible = true;
    options.inversion = REMLInversion::Policy{0, 0, 0.01};

    const REMLReducedModel::Input<Scalar> input{
        components, fixture.fullIndices, reduced, covariates, phenotype,
        fixture.names, ySsq, true};
    REMLReducedModel::Result result;
    std::string console;
    {
        CoutCapture capture;
        result = REMLReducedModel::evaluate(input, options, inverseV, projection);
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

    if (!check(result.method == 2,
               "fixed-variance reduced model did not leave method 2")) return false;
    if (!check(result.informationNotInvertible,
               "fixed-variance reduced model lost inherited information state")) {
        return false;
    }
    if (!expectClose(inverseV, oracle.inverseV, tolerance,
                     "fixed-variance reduced inverse V")) return false;
    if (!expectClose(projection, oracle.projection, tolerance,
                     "fixed-variance reduced projection")) return false;
    if (!expectDouble(result.logLikelihood, oracle.logLikelihood, tolerance,
                      "fixed-variance reduced log likelihood")) return false;
    if (!check(std::fabs(result.logLikelihood - updatedOracle.logLikelihood) > 1e-6,
               "fixed-variance reduced likelihood matches the EM-updated state")) {
        return false;
    }
    return true;
}

} // namespace

int main() {
    bool success = true;
    success = testSingleComponentEarlyReturn<float>() && success;
    success = testSingleComponentEarlyReturn<double>() && success;
    success = testReducedOneStepEm<float>() && success;
    success = testReducedOneStepEm<double>() && success;
    success = testFixedVarianceInheritance<float>() && success;
    success = testFixedVarianceInheritance<double>() && success;
    if (!success) {
        std::cerr << "analysis.reml_reduced_model failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_reduced_model passed" << std::endl;
    return 0;
}
