#include "analysis/reml/REMLBending.h"
#include "analysis/reml/REMLConstraints.h"
#include "analysis/reml/REMLDesign.h"
#include "analysis/reml/REMLInformation.h"
#include "analysis/reml/REMLInitialization.h"
#include "analysis/reml/REMLPrediction.h"
#include "analysis/reml/REMLResidual.h"
#include "analysis/reml/REMLSampleLayout.h"
#include "analysis/reml/WithinFamilyREML.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include <unistd.h>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool expectClose(double actual, double expected, double tolerance,
                 const std::string& label) {
    if (std::fabs(actual - expected) <= tolerance * std::max(1.0, std::fabs(expected))) {
        return true;
    }
    std::cerr << label << ": " << actual << " != " << expected << std::endl;
    return false;
}

std::filesystem::path tempDirectory() {
    const std::filesystem::path directory =
        std::filesystem::temp_directory_path() /
        ("gcta_reml_branch_edges_" + std::to_string(static_cast<long long>(::getpid())));
    std::filesystem::create_directories(directory);
    return directory;
}

bool testEmptySampleLayout() {
    const std::vector<std::string> noFamilies;
    const std::vector<std::string> noIndividuals;
    const std::vector<int> noKeep;
    const std::vector<std::string> noPhenotypeIds;
    const std::vector<std::vector<std::string>> noPhenotypeValues;

    const REMLSampleLayout::SampleMap samples =
        REMLSampleLayout::makeSampleMap(noFamilies, noIndividuals, noKeep);
    if (!check(samples.ids.empty() && samples.idRows.empty(),
               "empty keep did not produce an empty sample map")) return false;

    const auto phenotype = REMLSampleLayout::fillPhenotype<double>(
        samples.idRows, 0, noPhenotypeIds, noPhenotypeValues, 1);
    if (!check(phenotype.size() == 0, "empty fillPhenotype did not stay empty")) return false;

    std::map<std::string, int> rows;
    rows.insert(std::pair<std::string, int>("F1:I0", 0));
    const auto zeroPhenotype = REMLSampleLayout::fillPhenotype<double>(
        rows, 1, noPhenotypeIds, noPhenotypeValues, 1);
    if (!check(zeroPhenotype.size() == 1 && zeroPhenotype[0] == 0.0,
               "fillPhenotype without records did not zero the row")) return false;

    const auto layout = REMLSampleLayout::alignPhenotype<double>(
        noFamilies, noIndividuals, noKeep, noPhenotypeIds, noPhenotypeValues, 1);
    if (!check(layout.ids.empty() && layout.idRows.empty() &&
                   layout.phenotype.size() == 0,
               "empty alignPhenotype did not stay empty")) return false;

    return true;
}

bool testEmptyPrediction(const std::filesystem::path& directory) {
    const std::vector<REMLPrediction::Matrix<double>> denseComponents;
    const REMLPrediction::Components<double> sparseComponents;
    const std::vector<int> noIndices;
    const Eigen::VectorXd noVariance(0);
    const Eigen::VectorXd py = (Eigen::VectorXd(2) << 0.5, -0.5).finished();

    const auto dense = REMLPrediction::randomEffects<double>(
        denseComponents, noIndices, py, noVariance);
    if (!check(dense.rows() == 2 && dense.cols() == 0,
               "dense randomEffects with no components did not produce an empty block")) {
        return false;
    }
    const auto sparse = REMLPrediction::randomEffects<double>(
        sparseComponents, noIndices, py, noVariance);
    if (!check(sparse.rows() == 2 && sparse.cols() == 0,
               "sparse randomEffects with no components did not produce an empty block")) {
        return false;
    }

    const Eigen::MatrixXd inverseV = Eigen::MatrixXd::Identity(2, 2);
    const Eigen::MatrixXd inverseVX = Eigen::MatrixXd::Zero(2, 1);
    const Eigen::MatrixXd inverseXtVX = Eigen::MatrixXd::Identity(1, 1);
    const Eigen::MatrixXd covariates = Eigen::MatrixXd::Ones(2, 1);
    const auto crossValidated = REMLPrediction::crossValidatedBLUP<double>(
        denseComponents, noIndices, inverseV, inverseVX, inverseXtVX,
        covariates, py, noVariance);
    if (!check(crossValidated.fixedEffects.size() == 1 &&
                   crossValidated.bBlups.rows() == 2 &&
                   crossValidated.bBlups.cols() == 0 &&
                   crossValidated.cvBlups.cols() == 0,
               "crossValidatedBLUP with no components kept columns")) {
        return false;
    }

    const std::vector<std::string> fids{"F1", "F1"};
    const std::vector<std::string> pids{"I0", "I1"};
    const std::vector<int> noKeep;
    const std::string individualFile = (directory / "empty.indi.blp").string();
    REMLPrediction::writeIndividualEffects<double>(
        individualFile, fids, pids, noKeep, py, noVariance, Eigen::MatrixXd(0, 0));
    if (!check(std::filesystem::exists(individualFile) &&
                   std::filesystem::file_size(individualFile) == 0,
               "writeIndividualEffects with no kept samples wrote output")) {
        return false;
    }

    const std::string cvFile = (directory / "empty.indi.cvblp").string();
    std::ofstream output(cvFile.c_str());
    if (!check(static_cast<bool>(output), "could not open the cvBLUP scratch file")) return false;
    REMLPrediction::writeCrossValidatedEffects<double>(
        output, cvFile, fids, pids, noKeep, Eigen::MatrixXd(0, 0),
        Eigen::MatrixXd(0, 0));
    output.close();
    return check(std::filesystem::file_size(cvFile) == 0,
                 "writeCrossValidatedEffects with no kept samples wrote output");
}

bool testEmptyInformation() {
    const Eigen::MatrixXd projection = Eigen::MatrixXd::Identity(3, 3);
    const std::vector<REMLInformation::Matrix<double>> denseComponents;
    const REMLInformation::Components<double> sparseComponents;
    const std::vector<int> noIndices;

    REMLInformation::Vector<double> denseTraces;
    REMLInformation::traceProducts<double>(projection, denseComponents, noIndices,
                                           denseTraces);
    REMLInformation::Vector<double> sparseTraces;
    REMLInformation::traceProducts<double>(projection, sparseComponents, noIndices,
                                           sparseTraces);
    if (!check(denseTraces.size() == 0 && sparseTraces.size() == 0,
               "traceProducts with no components produced entries")) return false;

    REMLInformation::Matrix<double> denseInformation;
    REMLInformation::fisherInformation<double>(
        projection, denseComponents, noIndices, denseInformation);
    REMLInformation::Matrix<double> sparseInformation;
    REMLInformation::fisherInformation<double>(
        projection, sparseComponents, noIndices, sparseInformation);
    return check(denseInformation.rows() == 0 && denseInformation.cols() == 0 &&
                     sparseInformation.rows() == 0 && sparseInformation.cols() == 0,
                 "fisherInformation with no components produced a matrix");
}

bool testEmptyConstraintsAndResidual() {
    REMLConstraints::Vector<double> empty;
    if (!check(REMLConstraints::constrainUnivariate(empty, 1.0) == 0,
               "constrainUnivariate on an empty vector counted constraints")) {
        return false;
    }
    const std::vector<int> noPositions;
    if (!check(REMLConstraints::constrainBivariate(empty, noPositions, noPositions, 1.0) == 0,
               "constrainBivariate on empty vectors counted constraints")) {
        return false;
    }

    Eigen::MatrixXd residual(0, 0);
    const std::map<std::string, int> noRows;
    const std::vector<std::string> noWeights;
    const std::vector<double> noValues;
    REMLResidual::applyWeights(residual, noRows, noWeights, noValues);
    return check(residual.size() == 0, "applyWeights on an empty residual changed it");
}

bool testSingleComponentBendingAndFamily() {
    std::vector<Eigen::MatrixXd> components{Eigen::MatrixXd::Identity(3, 3)};
    const std::vector<int> indices{0};
    Eigen::MatrixXd inverseV;
    Eigen::MatrixXd projection;
    REMLBending::bendComponents(components, indices, 0.01, inverseV, projection);
    if (!check(inverseV.size() == 0 && projection.size() == 0,
               "single-component bendComponents changed its unwritten outputs")) {
        return false;
    }
    if (!check(components[0].isApprox(Eigen::MatrixXd::Identity(3, 3)),
               "single-component bendComponents modified the only component")) {
        return false;
    }

    const std::vector<Eigen::MatrixXd> dense{Eigen::MatrixXd::Identity(3, 3)};
    WithinFamilyREML::Components<double> sparse;
    WithinFamilyREML::sparsify<double>(dense, sparse, indices, 3);
    if (!check(sparse.size() == 1 && sparse[0].rows() == 3,
               "single-component sparsify produced the wrong size")) return false;

    Eigen::MatrixXd inverse;
    double logdet = 0.0;
    const Eigen::VectorXd variance = (Eigen::VectorXd(1) << 2.0).finished();
    if (!check(WithinFamilyREML::invert<double>(indices, sparse, 3, variance,
                                                inverse, logdet),
               "single-component within-family inversion failed")) {
        return false;
    }
    if (!check(std::fabs(inverse(0, 0) - 0.5) < 1e-12 &&
                   std::fabs(inverse(1, 2)) < 1e-12,
               "single-component within-family inverse differs")) return false;
    return expectClose(logdet, 3.0 * std::log(2.0), 1e-12,
                       "single-component within-family log determinant");
}

bool testDesignEdges() {
    const auto empty = REMLDesign::coefficientMatrix<double>({}, "too many", "single");
    if (!check(empty.rows() == 0 && empty.cols() == 0,
               "coefficientMatrix with no labels is not empty")) return false;

    const std::map<std::string, int> noRows;
    const REMLDesign::Matrix<double> noEnvironment(0, 0);
    const std::vector<REMLDesign::Matrix<double>> noFactors;
    const REMLDesign::Design<double> interceptOnly =
        REMLDesign::constructDesign<double>(3, noRows, false, 0, {}, {}, false, 0,
                                            {}, {}, noFactors, noEnvironment);
    if (!check(interceptOnly.columnCount == 1 &&
                   interceptOnly.matrix.rows() == 3 &&
                   interceptOnly.matrix.cols() == 1,
               "intercept-only design has the wrong shape")) return false;
    for (int row = 0; row < 3; row++) {
        if (!check(interceptOnly.matrix(row, 0) == 1.0,
                   "intercept-only design is not all ones")) return false;
    }

    Eigen::MatrixXd factor(3, 2);
    factor << 1.0, 0.0, 0.0, 1.0, 1.0, 1.0;
    const std::vector<REMLDesign::Matrix<double>> factors{factor};
    const REMLDesign::Design<double> withFactor =
        REMLDesign::constructDesign<double>(3, noRows, false, 0, {}, {}, false, 0,
                                            {}, {}, factors, noEnvironment);
    if (!check(withFactor.columnCount == 2 && withFactor.matrix.cols() == 2,
               "environment-only design has the wrong shape")) return false;
    for (int row = 0; row < 3; row++) {
        if (!check(withFactor.matrix(row, 1) == factor(row, 1),
                   "environment dummy column differs")) return false;
    }
    return true;
}

bool testInitializationCovariancePriors() {
    REMLInitialization::Layout layout;
    layout.componentCount = 5;
    layout.trait1 = {0, 2};
    layout.trait2 = {1, 3};
    layout.covariance = {4};
    const std::vector<double> proportions{0.2, 0.3, 0.2, 0.1, 0.4};

    REMLInitialization::Vector<double> values(1);
    values[0] = -123.0;
    REMLInitialization::initialize<double>({}, proportions, 2.0, 3.0, layout,
                                           values);
    const double expectedCovariance = 0.4 * std::sqrt(2.0 * 3.0);
    return check(values.size() == 5, "covariance-prior initialization has the wrong size") &&
           expectClose(values[0], 0.4, 1e-12, "trait 1 first component") &&
           expectClose(values[2], 1.6, 1e-12, "trait 1 residual") &&
           expectClose(values[1], 0.6, 1e-12, "trait 2 first component") &&
           expectClose(values[3], 2.1, 1e-12, "trait 2 residual") &&
           expectClose(values[4], expectedCovariance, 1e-12, "covariance component");
}

} // namespace

int main() {
    const std::filesystem::path directory = tempDirectory();
    bool passed = true;
    passed = testEmptySampleLayout() && passed;
    passed = testEmptyPrediction(directory) && passed;
    passed = testEmptyInformation() && passed;
    passed = testEmptyConstraintsAndResidual() && passed;
    passed = testSingleComponentBendingAndFamily() && passed;
    passed = testDesignEdges() && passed;
    passed = testInitializationCovariancePriors() && passed;
    std::filesystem::remove_all(directory);
    if (!passed) {
        std::cerr << "analysis.reml_branch_edges failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_branch_edges passed" << std::endl;
    return 0;
}
