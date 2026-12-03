#include "analysis/reml/REMLAnalysis.h"

#include "analysis/stat/Distributions.h"
#include "analysis/reml/REMLInversion.h"
#include "analysis/reml/REMLReport.h"

#include "analysis/grm/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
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

bool expectDouble(double actual, double expected, double tolerance,
                  const char* label) {
    const double scale = std::max(1.0, std::fabs(expected));
    if (std::fabs(actual - expected) <= tolerance * scale) return true;
    std::cerr << label << ": actual " << actual << ", expected " << expected
              << std::endl;
    return false;
}

template <typename Scalar>
double toleranceFor() {
    return std::is_same<Scalar, double>::value ? 1e-8 : 1e-4;
}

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

std::string readFile(const std::string& path) {
    std::ifstream input(path.c_str(), std::ios::binary);
    std::ostringstream content;
    content << input.rdbuf();
    return content.str();
}

bool fileExists(const std::string& path) {
    return std::filesystem::exists(path);
}

bool checkFile(const std::string& path, const std::string& expected,
               const char* label) {
    const std::string actual = readFile(path);
    if (actual == expected) return true;
    std::istringstream actualStream(actual);
    std::istringstream expectedStream(expected);
    std::string actualLine;
    std::string expectedLine;
    int line = 0;
    while (std::getline(actualStream, actualLine) && std::getline(expectedStream, expectedLine)) {
        line++;
        if (actualLine != expectedLine) {
            std::cerr << label << " line " << line << "\n  actual:   ["
                      << actualLine << "]\n  expected: [" << expectedLine << "]"
                      << std::endl;
            return false;
        }
    }
    std::cerr << label << " differs after line " << line << " (actual "
              << actual.size() << " bytes, expected " << expected.size()
              << " bytes)" << std::endl;
    return false;
}

std::string makeWorkDirectory() {
    const long long stamp = static_cast<long long>(
        std::chrono::steady_clock::now().time_since_epoch().count());
    const std::filesystem::path directory =
        std::filesystem::temp_directory_path() / ("gcta-reml-analysis-" + std::to_string(stamp));
    std::filesystem::create_directories(directory);
    return directory.string();
}

Eigen::MatrixXd ar1(int sampleCount, double rho) {
    Eigen::MatrixXd matrix(sampleCount, sampleCount);
    for (int i = 0; i < sampleCount; i++) {
        for (int j = 0; j < sampleCount; j++) {
            matrix(i, j) = std::pow(rho, std::abs(i - j));
        }
    }
    return matrix;
}

// Stored dense components for the univariate scenarios. Positions 1 and 3 are
// decoys that the non-contiguous component list never reads.
std::vector<Eigen::MatrixXd> univariateComponents(int sampleCount) {
    std::vector<Eigen::MatrixXd> components(5);
    const int numIndi = sampleCount;
    components[0] = ar1(numIndi, 0.35);
    components[1] = 0.10 * Eigen::MatrixXd::Identity(numIndi, numIndi);
    Eigen::MatrixXd second = ar1(numIndi, -0.20);
    components[2] = second;
    components[3] = 0.05 * Eigen::MatrixXd::Identity(numIndi, numIndi);
    components[4] = Eigen::MatrixXd::Identity(numIndi, numIndi);
    return components;
}

Eigen::MatrixXd univariateCovariates(int sampleCount) {
    Eigen::MatrixXd covariates(sampleCount, 2);
    for (int i = 0; i < sampleCount; i++) {
        covariates(i, 0) = 1.0;
        covariates(i, 1) = std::cos(0.31 * i);
    }
    return covariates;
}

Eigen::VectorXd univariatePhenotype(int sampleCount) {
    Eigen::VectorXd phenotype(sampleCount);
    for (int i = 0; i < sampleCount; i++) {
        phenotype[i] = std::sin(0.9 * i) + 0.3 * std::cos(0.2 * i);
    }
    return phenotype;
}

double phenotypicVariance(const Eigen::VectorXd& phenotype) {
    const Eigen::VectorXd centered = phenotype.array() - phenotype.mean();
    return centered.squaredNorm() / (phenotype.size() - 1.0);
}

struct DenseModel {
    Eigen::MatrixXd covariance;
    Eigen::MatrixXd inverseV;
    Eigen::MatrixXd inverseVX;
    Eigen::MatrixXd inverseXtVX;
    Eigen::MatrixXd projection;
    Eigen::VectorXd Py;
    double logdetV = 0.0;
    double logdetX = 0.0;
    double logLikelihood = 0.0;
};

// Independent restatement of V = sum(v_i A_i), its inverse and log
// determinant, B = Vi X, C = (X' Vi X)^-1, P = Vi - B C B', and the restricted
// log likelihood.
DenseModel buildDenseModel(const std::vector<Eigen::MatrixXd>& components,
                           const std::vector<int>& indices,
                           const Eigen::MatrixXd& covariates,
                           const Eigen::VectorXd& phenotype,
                           const Eigen::VectorXd& variance) {
    DenseModel model;
    const auto sampleCount = static_cast<int>(phenotype.size());
    model.covariance = Eigen::MatrixXd::Zero(sampleCount, sampleCount);
    for (std::size_t i = 0; i < indices.size(); i++) {
        model.covariance += variance[i] * components[indices[i]];
    }
    Eigen::LLT<Eigen::MatrixXd> decomposition(model.covariance);
    model.logdetV =
        2.0 * decomposition.matrixLLT().diagonal().array().log().sum();
    model.inverseV =
        decomposition.solve(Eigen::MatrixXd::Identity(sampleCount, sampleCount));
    model.inverseVX = model.inverseV * covariates;
    model.inverseXtVX = covariates.transpose() * model.inverseVX;
    Eigen::LLT<Eigen::MatrixXd> covariateDecomposition(model.inverseXtVX);
    model.logdetX =
        2.0 * covariateDecomposition.matrixLLT().diagonal().array().log().sum();
    model.inverseXtVX = covariateDecomposition.solve(
        Eigen::MatrixXd::Identity(covariates.cols(), covariates.cols()));
    model.projection = model.inverseV - model.inverseVX * model.inverseXtVX * model.inverseVX.transpose();
    model.Py = model.projection * phenotype;
    model.logLikelihood = -0.5 * ((model.logdetX + model.logdetV) + phenotype.dot(model.Py));
    return model;
}

Eigen::MatrixXd fisherInformation(const Eigen::MatrixXd& projection,
                                  const std::vector<Eigen::MatrixXd>& components,
                                  const std::vector<int>& indices) {
    const auto componentCount = static_cast<int>(indices.size());
    std::vector<Eigen::MatrixXd> products(componentCount);
    for (int i = 0; i < componentCount; i++) {
        products[i] = projection * components[indices[i]];
    }
    Eigen::MatrixXd information(componentCount, componentCount);
    for (int i = 0; i < componentCount; i++) {
        for (int j = 0; j <= i; j++) {
            const double value = (products[i] * products[j]).trace();
            information(i, j) = information(j, i) = value;
        }
    }
    return information;
}

// Restates the average-information matrix: entry (i,j) is
// 0.5 * (A_i Py)' P (A_j Py).
Eigen::MatrixXd averageInformation(const Eigen::MatrixXd& projection,
                                   const std::vector<Eigen::MatrixXd>& components,
                                   const std::vector<int>& indices,
                                   const Eigen::VectorXd& Py) {
    const auto componentCount = static_cast<int>(indices.size());
    std::vector<Eigen::VectorXd> products(componentCount);
    for (int i = 0; i < componentCount; i++) {
        products[i] = components[indices[i]] * Py;
    }
    Eigen::MatrixXd information(componentCount, componentCount);
    for (int i = 0; i < componentCount; i++) {
        for (int j = 0; j <= i; j++) {
            const double value =
                0.5 * products[i].dot(projection * products[j]);
            information(i, j) = information(j, i) = value;
        }
    }
    return information;
}

Eigen::VectorXd expectationMaximizationUpdate(
    const DenseModel& model, const std::vector<Eigen::MatrixXd>& components,
    const std::vector<int>& indices, const Eigen::VectorXd& variance,
    int sampleCount) {
    Eigen::VectorXd updated = variance;
    for (std::size_t i = 0; i < indices.size(); i++) {
        const Eigen::MatrixXd& component = components[indices[i]];
        const double trace = (model.projection * component).trace();
        const double score = model.Py.dot(component * model.Py);
        updated[i] -= variance[i] * variance[i] * (trace - score) / sampleCount;
    }
    return updated;
}

struct AiStep {
    Eigen::VectorXd variance;
    Eigen::MatrixXd information;
};

// One AI step from the initial state as the optimizer takes it: the step is
// shortened to 0.316 while the previous log-likelihood gap is above one.
AiStep averageInformationStep(const DenseModel& model,
                              const std::vector<Eigen::MatrixXd>& components,
                              const std::vector<int>& indices,
                              const Eigen::VectorXd& variance,
                              int sampleCount, double previousDifference) {
    AiStep step;
    const auto componentCount = static_cast<int>(indices.size());
    Eigen::VectorXd traces(componentCount);
    Eigen::VectorXd scores(componentCount);
    for (int i = 0; i < componentCount; i++) {
        const Eigen::MatrixXd& component = components[indices[i]];
        traces[i] = (model.projection * component).trace();
        scores[i] = model.Py.dot(component * model.Py);
    }
    scores = -0.5 * (traces - scores);
    step.information = averageInformation(model.projection, components, indices,
                                          model.Py);
    Eigen::LLT<Eigen::MatrixXd> decomposition(step.information);
    step.information = decomposition.solve(
        Eigen::MatrixXd::Identity(componentCount, componentCount));
    const double stepScale = previousDifference > 1.0 ? 0.316 : 1.0;
    step.variance = variance + stepScale * (step.information * scores);
    return step;
}

struct SummaryOracle {
    double vp1Estimate = 0.0;
    double vp1Variance = 0.0;
    double vp2Estimate = 0.0;
    double vp2Variance = 0.0;
    Eigen::VectorXd hsqEstimate;
    Eigen::VectorXd hsqVariance;
};

struct VarianceLayoutOracle {
    std::vector<int> trait1;
    std::vector<int> trait2;
    std::vector<int> covariance;
};

VarianceLayoutOracle univariateLayout(int componentCount) {
    VarianceLayoutOracle layout;
    layout.trait1.resize(componentCount);
    for (int i = 0; i < componentCount; i++) layout.trait1[i] = i;
    return layout;
}

// Independent restatement of Vp, its sampling variance and the
// delta-method heritability variance.
SummaryOracle buildSummaryOracle(const Eigen::VectorXd& variance,
                                 const Eigen::MatrixXd& information,
                                 const VarianceLayoutOracle& layout) {
    SummaryOracle summary;
    for (int i : layout.trait1) {
        summary.vp1Estimate += variance[i];
        for (int j : layout.trait1) summary.vp1Variance += information(i, j);
    }
    for (int i : layout.trait2) {
        summary.vp2Estimate += variance[i];
        for (int j : layout.trait2) summary.vp2Variance += information(i, j);
    }
    summary.hsqEstimate = Eigen::VectorXd::Zero(variance.size());
    summary.hsqVariance = Eigen::VectorXd::Zero(variance.size());
    const int componentCount = static_cast<int>(variance.size());
    for (int component = 0; component < componentCount; component++) {
        const auto trait1 =
            std::find(layout.trait1.begin(), layout.trait1.end(), component);
        const auto trait2 =
            std::find(layout.trait2.begin(), layout.trait2.end(), component);
        double vp = 0.0;
        double vpVariance = 0.0;
        std::vector<int> trait;
        if (trait1 != layout.trait1.end()) {
            vp = summary.vp1Estimate;
            vpVariance = summary.vp1Variance;
            trait = layout.trait1;
        } else if (trait2 != layout.trait2.end()) {
            vp = summary.vp2Estimate;
            vpVariance = summary.vp2Variance;
            trait = layout.trait2;
        } else {
            continue;
        }
        double covariance = 0.0;
        for (int j : trait) covariance += information(component, j);
        const double value = variance[component];
        summary.hsqEstimate[component] = value / vp;
        summary.hsqVariance[component] = (value / vp) * (value / vp) * (information(component, component) / (value * value) + vpVariance / (vp * vp) - 2.0 * covariance / (value * vp));
    }
    return summary;
}

double sumHeritabilityVariance(const Eigen::VectorXd& variance,
                               const Eigen::MatrixXd& information,
                               const SummaryOracle& summary) {
    const auto componentCount = static_cast<int>(variance.size());
    double total = 0.0;
    double totalVariance = 0.0;
    double covariance = 0.0;
    for (int i = 0; i < componentCount - 1; i++) {
        total += variance[i];
        for (int j = 0; j < componentCount - 1; j++) {
            totalVariance += information(i, j);
        }
        for (int j = 0; j < componentCount; j++) covariance += information(i, j);
    }
    const double vp = summary.vp1Estimate;
    const double vpVariance = summary.vp1Variance;
    return (total / vp) * (total / vp) * (totalVariance / (total * total) + vpVariance / (vp * vp) - 2.0 * covariance / (total * vp));
}

struct CorrelationOracle {
    std::vector<std::string> names;
    std::vector<double> estimates;
    std::vector<double> variances;
};

CorrelationOracle buildCorrelationOracle(const Eigen::VectorXd& variance,
                                         const Eigen::MatrixXd& information,
                                         const VarianceLayoutOracle& layout) {
    CorrelationOracle correlation;
    const int componentCount = static_cast<int>(layout.trait1.size()) - 1;
    for (int i = 0; i < componentCount; i++) {
        const double v1 = variance[layout.trait1[i]];
        const double v2 = variance[layout.trait2[i]];
        const double covarianceValue = variance[layout.covariance[i]];
        const double varV1 = information(layout.trait1[i], layout.trait1[i]);
        const double varV2 = information(layout.trait2[i], layout.trait2[i]);
        const double varC = information(layout.covariance[i], layout.covariance[i]);
        const double covV1V2 =
            information(layout.trait1[i], layout.trait2[i]);
        const double covV1C =
            information(layout.trait1[i], layout.covariance[i]);
        const double covV2C =
            information(layout.trait2[i], layout.covariance[i]);
        double estimate = 0.0;
        double estimateVariance = 0.0;
        if (v1 * v2 > 0) {
            estimate = std::sqrt(v1 * v2);
            if (estimate > 0) estimate = covarianceValue / estimate;
            estimateVariance = estimate * estimate * (varV1 / (4.0 * v1 * v1) + varV2 / (4.0 * v2 * v2) + varC / (covarianceValue * covarianceValue) + covV1V2 / (2.0 * v1 * v2) - covV1C / (v1 * covarianceValue) - covV2C / (v2 * covarianceValue));
        }
        correlation.names.push_back(componentCount == 1
                                        ? "rG"
                                        : "rG" + std::to_string(i + 1));
        correlation.estimates.push_back(estimate);
        correlation.variances.push_back(estimateVariance);
    }
    return correlation;
}

std::string formatUnivariateReport(
    const std::vector<std::string>& variableNames,
    const Eigen::VectorXd& variance, const Eigen::VectorXd& standardErrors,
    double vpEstimate, double vpStandardError,
    const std::vector<std::string>& heritabilityNames,
    const Eigen::VectorXd& heritabilityEstimate,
    const Eigen::VectorXd& heritabilityStandardError, bool hasSum,
    double sumEstimate, double sumStandardError, bool estimateFixedEffects,
    const Eigen::VectorXd& fixedEffects,
    const Eigen::VectorXd& fixedStandardErrors, double logLikelihood,
    bool hasReducedModel, double reducedLogLikelihood, double likelihoodRatio,
    int degreesOfFreedom, double pValue, int sampleCount) {
    std::ostringstream report;
    report << "Source\tVariance\tSE" << std::setiosflags(std::ios::fixed)
           << std::setprecision(6) << std::endl;
    const int numVarianceComponents = static_cast<int>(variance.size());
    for (int i = 0; i < numVarianceComponents; i++) {
        report << variableNames[i] << "\t" << variance[i] << "\t"
               << standardErrors[i] << std::endl;
    }
    report << "Vp\t" << vpEstimate << "\t" << vpStandardError << std::endl;
    const int numHeritabilityValues =
        static_cast<int>(heritabilityEstimate.size());
    for (int i = 0; i < numHeritabilityValues; i++) {
        report << heritabilityNames[i] << "\t" << heritabilityEstimate[i]
               << "\t" << heritabilityStandardError[i] << std::endl;
    }
    if (hasSum) {
        report << "\nSum of V(G)/Vp\t" << sumEstimate << "\t"
               << sumStandardError << std::endl;
    }
    report << "logL\t" << std::setprecision(3) << logLikelihood << std::endl;
    if (hasReducedModel) {
        report << "logL0\t" << std::setprecision(3) << reducedLogLikelihood
               << std::endl;
        report << "LRT\t" << std::setprecision(3) << likelihoodRatio << std::endl;
        report << "df\t" << std::setprecision(1) << degreesOfFreedom << std::endl;
        report << "Pval\t" << std::scientific << std::setprecision(4) << pValue
               << std::fixed << std::endl;
    }
    report << "n\t" << sampleCount << std::endl;
    if (estimateFixedEffects) {
        report << "\nFix_eff\tSE" << std::endl;
        const int numFixedEffects = static_cast<int>(fixedEffects.size());
        for (int i = 0; i < numFixedEffects; i++) {
            report << std::setprecision(6) << fixedEffects[i] << "\t"
                   << fixedStandardErrors[i] << std::endl;
        }
    }
    return report.str();
}

std::string formatBivariateReport(
    const std::vector<std::string>& variableNames,
    const Eigen::VectorXd& variance, const Eigen::VectorXd& standardErrors,
    double vp1Estimate, double vp1StandardError, double vp2Estimate,
    double vp2StandardError,
    const std::vector<std::string>& heritabilityNames,
    const std::vector<double>& heritabilityEstimate,
    const std::vector<double>& heritabilityStandardError,
    const CorrelationOracle& correlation, double logLikelihood,
    bool hasFixedCorrelation, double fixedLogLikelihood,
    const std::vector<double>& fixedValues, double likelihoodRatio,
    double pValue, int sampleCount, bool estimateFixedEffects,
    const Eigen::VectorXd& fixedEffects,
    const Eigen::VectorXd& fixedStandardErrors) {
    std::ostringstream report;
    report << "Source\tVariance\tSE" << std::setiosflags(std::ios::fixed)
           << std::setprecision(6) << std::endl;
    const int numVarianceComponents = static_cast<int>(variance.size());
    for (int i = 0; i < numVarianceComponents; i++) {
        report << variableNames[i] << "\t" << variance[i] << "\t"
               << standardErrors[i] << std::endl;
    }
    report << "Vp_tr1\t" << vp1Estimate << "\t" << vp1StandardError << std::endl;
    report << "Vp_tr2\t" << vp2Estimate << "\t" << vp2StandardError << std::endl;
    for (std::size_t i = 0; i < heritabilityNames.size(); i++) {
        report << heritabilityNames[i] << "\t" << heritabilityEstimate[i]
               << "\t" << heritabilityStandardError[i] << std::endl;
    }
    for (std::size_t i = 0; i < correlation.names.size(); i++) {
        report << correlation.names[i] << "\t" << correlation.estimates[i]
               << "\t" << std::sqrt(correlation.variances[i]) << std::endl;
    }
    report << "logL\t" << std::setprecision(3) << logLikelihood << std::endl;
    if (hasFixedCorrelation) {
        report << "logL0\t" << std::setprecision(3) << fixedLogLikelihood
               << " (when rG fixed at ";
        const int numFixedValues = static_cast<int>(fixedValues.size()) - 1;
        for (int i = 0; i < numFixedValues; i++) {
            report << fixedValues[i] << "\t";
        }
        report << fixedValues[fixedValues.size() - 1] << ")" << std::endl;
        report << "LRT\t" << std::setprecision(3) << likelihoodRatio << std::endl;
        report << "df\t" << std::setprecision(1) << fixedValues.size()
               << std::endl;
        report << "Pval\t" << std::scientific << std::setprecision(4) << pValue
               << std::fixed << " (one-tailed test)" << std::endl;
    }
    report << "n\t" << sampleCount << std::endl;
    if (estimateFixedEffects) {
        report << "\nFix_eff\tSE" << std::endl;
        const int numFixedEffects = static_cast<int>(fixedEffects.size());
        for (int i = 0; i < numFixedEffects; i++) {
            report << std::setprecision(6) << fixedEffects[i] << "\t"
                   << fixedStandardErrors[i] << std::endl;
        }
    }
    return report.str();
}

std::string formatIndividualEffects(
    const std::vector<std::string>& familyIds,
    const std::vector<std::string>& individualIds, const std::vector<int>& keep,
    const Eigen::VectorXd& Py, const Eigen::VectorXd& variance,
    const Eigen::MatrixXd& randomEffects) {
    std::ostringstream output;
    for (std::size_t i = 0; i < keep.size(); i++) {
        output << familyIds[keep[i]] << "\t" << individualIds[keep[i]] << "\t";
        const int numVarianceComponents =
            static_cast<int>(variance.size());
        for (int j = 0; j < numVarianceComponents; j++) {
            output << std::setprecision(6) << Py[i] * variance[j] << "\t"
                   << randomEffects(i, j) << "\t";
        }
        output << std::endl;
    }
    return output.str();
}

std::string formatCrossValidatedEffects(
    const std::vector<std::string>& familyIds,
    const std::vector<std::string>& individualIds, const std::vector<int>& keep,
    const Eigen::MatrixXd& bBlups, const Eigen::MatrixXd& cvBlups) {
    std::ostringstream output;
    for (std::size_t i = 0; i < keep.size(); i++) {
        output << familyIds[keep[i]] << "\t" << individualIds[keep[i]] << "\t";
        for (int j = 0; j < bBlups.cols(); j++) {
            output << std::setprecision(6) << bBlups(i, j) << "\t"
                   << cvBlups(i, j) << "\t";
        }
        output << std::endl;
    }
    return output.str();
}

struct CrossValidationOracle {
    Eigen::VectorXd fixedEffects;
    Eigen::MatrixXd bBlups;
    Eigen::MatrixXd cvBlups;
};

// Independent leave-one-out restatement of REML cross-validation.
CrossValidationOracle buildCrossValidationOracle(
    const DenseModel& model, const std::vector<Eigen::MatrixXd>& components,
    const std::vector<int>& indices, const Eigen::MatrixXd& covariates,
    const Eigen::VectorXd& phenotype, const Eigen::VectorXd& variance) {
    CrossValidationOracle prediction;
    const auto sampleCount = static_cast<int>(phenotype.size());
    const auto componentCount = static_cast<int>(indices.size());
    const Eigen::MatrixXd xt =
        model.inverseXtVX * model.inverseVX.transpose();
    prediction.fixedEffects = xt * phenotype;
    const Eigen::MatrixXd xProjection = covariates * xt;
    const Eigen::VectorXd projectionDiagonal = xProjection.diagonal();
    const Eigen::VectorXd fixedEffectPrediction = xProjection * phenotype;
    const Eigen::VectorXd leaveOneOut =
        (fixedEffectPrediction - projectionDiagonal.cwiseProduct(phenotype))
            .array() /
        (1.0 - projectionDiagonal.array());
    const Eigen::VectorXd residual = phenotype - leaveOneOut;
    const Eigen::VectorXd centered =
        residual.array() - residual.mean();
    const Eigen::VectorXd base = model.inverseV * centered;
    prediction.bBlups.resize(sampleCount, componentCount);
    prediction.cvBlups.resize(sampleCount, componentCount);
    for (int i = 0; i < componentCount; i++) {
        const Eigen::MatrixXd& component = components[indices[i]];
        prediction.bBlups.col(i) = base * variance[i];
        const Eigen::VectorXd blup = component * prediction.bBlups.col(i);
        Eigen::VectorXd diagonal(sampleCount);
        for (int j = 0; j < sampleCount; j++) {
            diagonal[j] = component.col(j).dot(model.inverseV.col(j)) * variance[i];
        }
        prediction.cvBlups.col(i) =
            (blup - diagonal.cwiseProduct(centered)).array() / (1.0 - diagonal.array());
    }
    return prediction;
}

using SparseD = Eigen::SparseMatrix<double, Eigen::ColMajor, long long>;

Eigen::MatrixXd denseOf(const SparseD& sparse) {
    return Eigen::MatrixXd(sparse);
}

SparseD tridiagonalComponent(int sampleCount) {
    std::vector<Eigen::Triplet<double, long long>> triplets;
    for (int i = 0; i < sampleCount; i++) {
        triplets.emplace_back(i, i, 1.0);
        if (i + 1 < sampleCount) {
            triplets.emplace_back(i, i + 1, 0.15);
            triplets.emplace_back(i + 1, i, 0.15);
        }
    }
    SparseD matrix(sampleCount, sampleCount);
    matrix.setFromTriplets(triplets.begin(), triplets.end());
    return matrix;
}

SparseD identityComponent(int sampleCount) {
    SparseD matrix(sampleCount, sampleCount);
    matrix.setIdentity();
    return matrix;
}

template <typename Scalar>
std::vector<REMLAnalysis::Matrix<Scalar>> castDense(
    const std::vector<Eigen::MatrixXd>& input) {
    std::vector<REMLAnalysis::Matrix<Scalar>> result(input.size());
    for (std::size_t i = 0; i < input.size(); i++) {
        result[i] = input[i].template cast<Scalar>();
    }
    return result;
}

template <typename Scalar>
REMLAnalysis::Components<Scalar> castSparse(const std::vector<SparseD>& input) {
    REMLAnalysis::Components<Scalar> result(input.size());
    for (std::size_t i = 0; i < input.size(); i++) {
        result[i] = input[i].template cast<Scalar>();
    }
    return result;
}

template <typename Scalar>
struct Harness {
    using Matrix = REMLAnalysis::Matrix<Scalar>;
    using Vector = REMLAnalysis::Vector<Scalar>;
    using Components = REMLAnalysis::Components<Scalar>;

    std::vector<Matrix> components;
    std::vector<int> componentIndices;
    std::vector<int> reducedComponentIndices;
    Matrix covariates;
    Vector phenotype;
    std::vector<std::string> variableNames;
    std::vector<std::string> heritabilityNames;
    int sampleCount = 0;
    double phenotypicVariance = 0.0;
    double secondPhenotypicVariance = 0.0;
    std::vector<double> priorProportions;
    std::vector<double> priorVariances;
    bool bivariate = false;
    bool withinFamily = false;
    bool ignoreResidualCovariance = false;
    bool noCorrelationConstraint = false;
    int maxIterations = 1;
    bool fixedVariance = false;
    bool forceConverge = false;
    bool noConverge = false;
    bool allowConstrainedRun = false;
    REMLInversion::Policy inversion{0, 0, 0.01};
    Matrix inverseV;
    Matrix projection;
    int method = 0;
    bool informationNotInvertible = false;
    int vInverseMethod = 0;
    Components componentsSparse;
    Components originalComponentsSparse;
    std::vector<std::vector<int>> layout;
    std::vector<std::vector<int>> previousLayout;
    std::vector<double> fixedCorrelationValues;
    bool predictRandomEffects = false;
    bool estimateFixedEffects = false;
    bool estimateFixedEffectVariance = false;
    bool noConstraint = false;
    bool noLikelihoodRatioTest = false;
    bool associationOnly = false;
    bool crossValidation = false;
    Vector fixedEffects;
    REMLReport::CaseControl trait1;
    REMLReport::CaseControl trait2;
    std::vector<std::string> familyIds;
    std::vector<std::string> individualIds;
    std::vector<int> keep;
    std::string outputPrefix;
};

template <typename Scalar>
REMLAnalysis::Input<Scalar> makeInput(Harness<Scalar>& harness) {
    return REMLAnalysis::Input<Scalar>{
        harness.components,
        harness.componentIndices,
        harness.reducedComponentIndices,
        harness.covariates,
        harness.phenotype,
        harness.variableNames,
        harness.heritabilityNames,
        harness.sampleCount,
        harness.phenotypicVariance,
        harness.secondPhenotypicVariance,
        harness.priorProportions,
        harness.priorVariances,
        harness.bivariate,
        harness.withinFamily,
        harness.ignoreResidualCovariance,
        harness.noCorrelationConstraint,
        harness.maxIterations,
        harness.fixedVariance,
        harness.forceConverge,
        harness.noConverge,
        harness.allowConstrainedRun,
        harness.inversion,
        harness.inverseV,
        harness.projection,
        harness.method,
        harness.informationNotInvertible,
        harness.vInverseMethod,
        harness.componentsSparse,
        harness.originalComponentsSparse,
        harness.layout,
        harness.previousLayout,
        harness.fixedCorrelationValues,
        harness.predictRandomEffects,
        harness.estimateFixedEffects,
        harness.estimateFixedEffectVariance,
        harness.noConstraint,
        harness.noLikelihoodRatioTest,
        harness.associationOnly,
        harness.crossValidation,
        harness.fixedEffects,
        harness.trait1,
        harness.trait2,
        harness.familyIds,
        harness.individualIds,
        harness.keep,
        harness.outputPrefix};
}

template <typename Scalar>
Eigen::MatrixXd denseSparse(const REMLAnalysis::Sparse<Scalar>& sparse) {
    return Eigen::MatrixXd(sparse.template toDense().template cast<double>());
}

SparseD toSparse(const Eigen::MatrixXd& dense) {
    std::vector<Eigen::Triplet<double, long long>> triplets;
    for (int j = 0; j < dense.cols(); j++) {
        for (int i = 0; i < dense.rows(); i++) {
            if (dense(i, j) != 0.0) triplets.emplace_back(i, j, dense(i, j));
        }
    }
    SparseD sparse(dense.rows(), dense.cols());
    sparse.setFromTriplets(triplets.begin(), triplets.end());
    return sparse;
}

template <typename Scalar>
void fillIdentifiers(Harness<Scalar>& harness) {
    for (int i = 0; i < harness.sampleCount; i++) {
        harness.familyIds.push_back("F" + std::to_string(i));
        harness.individualIds.push_back("I" + std::to_string(i));
        harness.keep.push_back(i);
    }
}

template <typename Scalar>
bool testDenseFullAndReduced(const std::string& work, bool withCrossValidation) {
    const int sampleCount = 20;
    const std::vector<Eigen::MatrixXd> components =
        univariateComponents(sampleCount);
    const std::vector<int> full = {0, 2, 4};
    const std::vector<int> reduced = {2, 4};
    const Eigen::MatrixXd covariates = univariateCovariates(sampleCount);
    const Eigen::VectorXd phenotype = univariatePhenotype(sampleCount);
    const Eigen::VectorXd priors =
        (Eigen::VectorXd(3) << 0.80, 0.25, 0.70).finished();
    const Eigen::VectorXd reducedInitial = Eigen::VectorXd::Constant(
        2, phenotypicVariance(phenotype) / 2.0);

    const DenseModel fullModel =
        buildDenseModel(components, full, covariates, phenotype, priors);
    const DenseModel reducedModel = buildDenseModel(
        components, reduced, covariates, phenotype, reducedInitial);
    const Eigen::MatrixXd fisher =
        fisherInformation(fullModel.projection, components, full);
    Eigen::LLT<Eigen::MatrixXd> fisherDecomposition(fisher);
    if (!check(fisherDecomposition.info() == Eigen::Success,
               "A/B Fisher information is not positive definite")) {
        return false;
    }
    const Eigen::MatrixXd fullInformation = 2.0 * fisherDecomposition.solve(
                                                      Eigen::MatrixXd::Identity(3, 3));

    const double tolerance = toleranceFor<Scalar>();
    bool success = true;
    success = check((fullModel.inverseV - reducedModel.inverseV).norm() > 1e-3 * std::max(1.0, fullModel.inverseV.norm()),
                    "A/B full and reduced inverse V cannot be distinguished") &&
              success;
    success = check(std::fabs(fullModel.logLikelihood - reducedModel.logLikelihood) > 1e-6,
                    "A/B full and reduced likelihoods cannot be distinguished") &&
              success;

    const SummaryOracle summary =
        buildSummaryOracle(priors, fullInformation, univariateLayout(3));
    Eigen::VectorXd standardErrors(3);
    for (int i = 0; i < 3; i++) {
        standardErrors[i] = std::sqrt(fullInformation(i, i));
    }
    Eigen::VectorXd hsqEstimate(2);
    Eigen::VectorXd hsqStandardError(2);
    for (int i = 0; i < 2; i++) {
        hsqEstimate[i] = summary.hsqEstimate[i];
        hsqStandardError[i] = std::sqrt(summary.hsqVariance[i]);
    }
    const double sumEstimate = (priors[0] + priors[1]) / summary.vp1Estimate;
    const double sumVariance =
        sumHeritabilityVariance(priors, fullInformation, summary);
    const Eigen::VectorXd fixedEffects = fullModel.inverseXtVX * (fullModel.inverseVX.transpose() * phenotype);
    Eigen::VectorXd fixedStandardErrors(2);
    for (int i = 0; i < 2; i++) {
        fixedStandardErrors[i] = std::sqrt(fullModel.inverseXtVX(i, i));
    }
    const double likelihoodRatio = std::max(
        0.0, 2.0 * (fullModel.logLikelihood - reducedModel.logLikelihood));
    const double pValue =
        0.5 * Distributions::chiSquareUpper(1.0, likelihoodRatio);

    const std::string expectedReport = formatUnivariateReport(
        {"V(G1)", "V(G2)", "V(e)"}, priors, standardErrors,
        summary.vp1Estimate, std::sqrt(summary.vp1Variance),
        {"V(G1)/Vp", "V(G2)/Vp"}, hsqEstimate, hsqStandardError, true,
        sumEstimate, std::sqrt(sumVariance), true, fixedEffects,
        fixedStandardErrors, fullModel.logLikelihood, true,
        reducedModel.logLikelihood, likelihoodRatio, 1, pValue, sampleCount);

    Eigen::MatrixXd uFull(sampleCount, 3);
    for (int j = 0; j < 3; j++) {
        uFull.col(j) = components[full[j]] * fullModel.Py * priors[j];
    }

    Harness<Scalar> harness;
    harness.components = castDense<Scalar>(components);
    harness.componentIndices = full;
    harness.reducedComponentIndices = reduced;
    harness.covariates = covariates.cast<Scalar>();
    harness.phenotype = phenotype.cast<Scalar>();
    harness.variableNames = {"V(G1)", "V(G2)", "V(e)", "unused3", "unused4"};
    harness.heritabilityNames = {"V(G1)/Vp", "V(G2)/Vp"};
    harness.sampleCount = sampleCount;
    harness.priorVariances = {0.80, 0.25, 0.70};
    harness.maxIterations = 1;
    harness.method = 1;
    harness.fixedVariance = true;
    harness.inversion = REMLInversion::Policy{0, 0, 0.01};
    harness.predictRandomEffects = true;
    harness.estimateFixedEffects = true;
    harness.crossValidation = withCrossValidation;
    harness.trait1 = REMLReport::CaseControl{false, 0.0, -1.0};
    harness.trait2 = REMLReport::CaseControl{false, 0.0, -1.0};
    fillIdentifiers(harness);
    harness.outputPrefix =
        work + (withCrossValidation ? "/scenario_b" : "/scenario_a");

    const REMLAnalysis::Result<Scalar> result =
        REMLAnalysis::run(makeInput(harness));

    success = expectDouble(harness.phenotypicVariance,
                           phenotypicVariance(phenotype), tolerance,
                           "A/B did not recompute the phenotypic variance") &&
              success;
    success = expectClose(result.variance, priors, tolerance,
                          "A/B returned full variance") &&
              success;
    success = check(harness.method == 2,
                    "A/B did not leave the reduced run's method") &&
              success;
    success = expectClose(harness.fixedEffects, fixedEffects, tolerance,
                          "A/B fixed effects") &&
              success;
    if (withCrossValidation) {
        success = expectClose(harness.inverseV, fullModel.inverseV, tolerance,
                              "B restored full inverse V") &&
                  success;
        success = expectClose(harness.projection, fullModel.projection, tolerance,
                              "B restored full projection") &&
                  success;
        const CrossValidationOracle cv = buildCrossValidationOracle(
            fullModel, components, full, covariates, phenotype, priors);
        success = expectClose(cv.fixedEffects, fixedEffects, tolerance,
                              "B cross-validation fixed effects") &&
                  success;
        if constexpr (std::is_same<Scalar, double>::value) {
            const std::string expectedCrossValidation =
                formatCrossValidatedEffects(harness.familyIds,
                                            harness.individualIds,
                                            harness.keep, cv.bBlups,
                                            cv.cvBlups);
            success = checkFile(harness.outputPrefix + ".indi.cvblp",
                                expectedCrossValidation,
                                "B .indi.cvblp") &&
                      success;
        }
    } else {
        success = expectClose(harness.inverseV, reducedModel.inverseV, tolerance,
                              "A final inverse V is not the reduced state") &&
                  success;
        success = expectClose(harness.projection, reducedModel.projection,
                              tolerance,
                              "A final projection is not the reduced state") &&
                  success;
        success = check(!fileExists(harness.outputPrefix + ".indi.cvblp"),
                        "A wrote a cross-validation file") &&
                  success;
    }

    if constexpr (std::is_same<Scalar, double>::value) {
        success = checkFile(harness.outputPrefix + ".hsq", expectedReport,
                            "A/B .hsq") &&
                  success;
        const std::string expectedIndividualFile = formatIndividualEffects(
            harness.familyIds, harness.individualIds, harness.keep,
            fullModel.Py, priors, uFull);
        success = checkFile(harness.outputPrefix + ".indi.blp",
                            expectedIndividualFile, "A/B .indi.blp") &&
                  success;
    }
    return success;
}

template <typename Scalar>
bool testAssociationOnly(const std::string& work) {
    const int sampleCount = 20;
    const std::vector<Eigen::MatrixXd> components =
        univariateComponents(sampleCount);
    const std::vector<int> full = {0, 2, 4};
    const Eigen::MatrixXd covariates = univariateCovariates(sampleCount);
    const Eigen::VectorXd phenotype = univariatePhenotype(sampleCount);
    const double tolerance = toleranceFor<Scalar>();

    const Eigen::VectorXd initial = Eigen::VectorXd::Constant(
        3, phenotypicVariance(phenotype) / 3.0);
    const DenseModel initialModel =
        buildDenseModel(components, full, covariates, phenotype, initial);
    const Eigen::VectorXd expected = expectationMaximizationUpdate(
        initialModel, components, full, initial, sampleCount);
    const Eigen::VectorXd fixedEffects = initialModel.inverseXtVX * (initialModel.inverseVX.transpose() * phenotype);

    Harness<Scalar> harness;
    harness.components = castDense<Scalar>(components);
    harness.componentIndices = full;
    harness.covariates = covariates.cast<Scalar>();
    harness.phenotype = phenotype.cast<Scalar>();
    harness.variableNames = {"V(G1)", "V(G2)", "V(e)", "unused3", "unused4"};
    harness.heritabilityNames = {"V(G1)/Vp", "V(G2)/Vp"};
    harness.sampleCount = sampleCount;
    harness.maxIterations = 1;
    harness.method = 0;
    harness.noConstraint = true;
    harness.noLikelihoodRatioTest = true;
    harness.associationOnly = true;
    harness.predictRandomEffects = true;
    harness.estimateFixedEffects = true;
    harness.crossValidation = true;
    harness.trait1 = REMLReport::CaseControl{false, 0.0, -1.0};
    harness.trait2 = REMLReport::CaseControl{false, 0.0, -1.0};
    fillIdentifiers(harness);
    harness.outputPrefix = work + "/scenario_d_association";

    const REMLAnalysis::Result<Scalar> first =
        REMLAnalysis::run(makeInput(harness));

    bool success = true;
    success = expectClose(first.variance, expected, tolerance,
                          "D association-only EM variance") &&
              success;
    success = check(harness.method == 2,
                    "D first association run did not leave method 2") &&
              success;
    success = expectClose(harness.inverseV, initialModel.inverseV, tolerance,
                          "D association-only inverse V") &&
              success;
    success = expectClose(harness.projection, initialModel.projection, tolerance,
                          "D association-only projection") &&
              success;
    success = expectClose(harness.fixedEffects, fixedEffects, tolerance,
                          "D association-only fixed effects") &&
              success;
    success = check(!fileExists(harness.outputPrefix + ".hsq"),
                    "D association-only wrote a report") &&
              success;
    success = check(!fileExists(harness.outputPrefix + ".indi.blp"),
                    "D association-only wrote individual effects") &&
              success;
    success = check(!fileExists(harness.outputPrefix + ".indi.cvblp"),
                    "D association-only wrote cross-validation effects") &&
              success;

    const Eigen::VectorXd exported = first.variance.template cast<double>();
    harness.priorVariances.assign(exported.data(),
                                  exported.data() + exported.size());
    harness.fixedVariance = true;
    harness.estimateFixedEffects = false;
    harness.outputPrefix = work + "/scenario_d_carry";
    const REMLAnalysis::Result<Scalar> second =
        REMLAnalysis::run(makeInput(harness));

    success = expectClose(second.variance, exported, tolerance,
                          "D second run did not keep the exported variance") &&
              success;
    success = check(harness.method == 2,
                    "D second run did not carry method 2 forward") &&
              success;
    const DenseModel secondModel =
        buildDenseModel(components, full, covariates, phenotype, exported);
    success = expectClose(harness.inverseV, secondModel.inverseV, tolerance,
                          "D second run inverse V") &&
              success;
    success = expectClose(harness.projection, secondModel.projection, tolerance,
                          "D second run projection") &&
              success;
    success = check(!fileExists(harness.outputPrefix + ".hsq"),
                    "D second association run wrote a report") &&
              success;
    return success;
}

template <typename Scalar>
bool testStickyInformationFlag(const std::string& work) {
    const int sampleCount = 20;
    const std::vector<Eigen::MatrixXd> components =
        univariateComponents(sampleCount);
    const std::vector<int> full = {0, 2, 4};
    const Eigen::MatrixXd covariates = univariateCovariates(sampleCount);
    const Eigen::VectorXd phenotype = univariatePhenotype(sampleCount);
    const Eigen::VectorXd priors =
        (Eigen::VectorXd(3) << 0.80, 0.25, 0.70).finished();
    const double tolerance = toleranceFor<Scalar>();

    const DenseModel initialModel =
        buildDenseModel(components, full, covariates, phenotype, priors);
    const AiStep step = averageInformationStep(
        initialModel, components, full, priors, sampleCount, 1000.0);
    Eigen::LLT<Eigen::MatrixXd> stepDecomposition(step.information);
    if (!check(stepDecomposition.info() == Eigen::Success,
               "E one-step AI information is not positive definite")) {
        return false;
    }

    const SummaryOracle summary =
        buildSummaryOracle(step.variance, step.information,
                           univariateLayout(3));
    Eigen::VectorXd standardErrors(3);
    for (int i = 0; i < 3; i++) {
        standardErrors[i] = std::sqrt(step.information(i, i));
    }
    Eigen::VectorXd hsqEstimate(2);
    Eigen::VectorXd hsqStandardError(2);
    for (int i = 0; i < 2; i++) {
        hsqEstimate[i] = summary.hsqEstimate[i];
        hsqStandardError[i] = std::sqrt(summary.hsqVariance[i]);
    }
    const double sumEstimate =
        (step.variance[0] + step.variance[1]) / summary.vp1Estimate;
    const double sumVariance = sumHeritabilityVariance(
        step.variance, step.information, summary);
    const std::string expectedReport = formatUnivariateReport(
        {"V(G1)", "V(G2)", "V(e)"}, step.variance, standardErrors,
        summary.vp1Estimate, std::sqrt(summary.vp1Variance),
        {"V(G1)/Vp", "V(G2)/Vp"}, hsqEstimate, hsqStandardError, true,
        sumEstimate, std::sqrt(sumVariance), false, Eigen::VectorXd(),
        Eigen::VectorXd(), initialModel.logLikelihood, false, 0.0, 0.0, 0, 0.0,
        sampleCount);

    Harness<Scalar> harness;
    harness.components = castDense<Scalar>(components);
    harness.componentIndices = full;
    harness.covariates = covariates.cast<Scalar>();
    harness.phenotype = phenotype.cast<Scalar>();
    harness.variableNames = {"V(G1)", "V(G2)", "V(e)", "unused3", "unused4"};
    harness.heritabilityNames = {"V(G1)/Vp", "V(G2)/Vp"};
    harness.sampleCount = sampleCount;
    harness.priorVariances = {0.80, 0.25, 0.70};
    harness.maxIterations = 5;
    harness.method = 0;
    harness.forceConverge = true;
    harness.informationNotInvertible = true;
    harness.noLikelihoodRatioTest = true;
    harness.inversion = REMLInversion::Policy{0, 0, 0.01};
    harness.trait1 = REMLReport::CaseControl{false, 0.0, -1.0};
    harness.trait2 = REMLReport::CaseControl{false, 0.0, -1.0};
    fillIdentifiers(harness);
    harness.outputPrefix = work + "/scenario_e";

    std::string console;
    REMLAnalysis::Result<Scalar> result;
    {
        CoutCapture capture;
        result = REMLAnalysis::run(makeInput(harness));
        console = capture.str();
    }

    bool success = true;
    success = expectClose(result.variance, step.variance, tolerance,
                          "E one-step AI variance") &&
              success;
    success = check(harness.method == 0, "E one-step AI changed method") && success;
    success = check(harness.informationNotInvertible,
                    "E cleared the sticky information flag") &&
              success;
    success = check(console.find(
                        "Sampling variance/covariance of the estimates of variance components:") == std::string::npos,
                    "E printed the sampling section") &&
              success;
    success = check(console.find("Summary result of REML analysis:") != std::string::npos,
                    "E did not print the summary") &&
              success;
    if constexpr (std::is_same<Scalar, double>::value) {
        success = checkFile(harness.outputPrefix + ".hsq", expectedReport,
                            "E .hsq") &&
                  success;
    }
    return success;
}

template <typename Scalar>
bool testWithinFamilySparse(const std::string& work) {
    const int sampleCount = 20;
    const SparseD sparseComponent = tridiagonalComponent(sampleCount);
    const SparseD sparseResidual = identityComponent(sampleCount);
    const std::vector<SparseD> sparse = {sparseComponent, sparseResidual};
    const std::vector<Eigen::MatrixXd> expanded = {denseOf(sparseComponent),
                                                   denseOf(sparseResidual)};
    const std::vector<int> full = {0, 1};
    const Eigen::MatrixXd covariates = univariateCovariates(sampleCount);
    const Eigen::VectorXd phenotype = univariatePhenotype(sampleCount);
    const Eigen::VectorXd priors =
        (Eigen::VectorXd(2) << 0.90, 0.60).finished();
    const double tolerance = toleranceFor<Scalar>();

    const DenseModel model =
        buildDenseModel(expanded, full, covariates, phenotype, priors);
    const Eigen::MatrixXd fisher =
        fisherInformation(model.projection, expanded, full);
    Eigen::LLT<Eigen::MatrixXd> fisherDecomposition(fisher);
    if (!check(fisherDecomposition.info() == Eigen::Success,
               "F Fisher information is not positive definite")) {
        return false;
    }
    const Eigen::MatrixXd information = 2.0 * fisherDecomposition.solve(
                                                  Eigen::MatrixXd::Identity(2, 2));
    const Eigen::VectorXd fixedEffects = model.inverseXtVX * (model.inverseVX.transpose() * phenotype);
    Eigen::MatrixXd randomEffects(sampleCount, 2);
    for (int j = 0; j < 2; j++) {
        randomEffects.col(j) = expanded[j] * model.Py * priors[j];
    }

    const SummaryOracle summary =
        buildSummaryOracle(priors, information, univariateLayout(2));
    Eigen::VectorXd standardErrors(2);
    for (int i = 0; i < 2; i++) {
        standardErrors[i] = std::sqrt(information(i, i));
    }
    Eigen::VectorXd hsqEstimate(1);
    Eigen::VectorXd hsqStandardError(1);
    hsqEstimate[0] = summary.hsqEstimate[0];
    hsqStandardError[0] = std::sqrt(summary.hsqVariance[0]);
    Eigen::VectorXd fixedStandardErrors(2);
    for (int i = 0; i < 2; i++) {
        fixedStandardErrors[i] = std::sqrt(model.inverseXtVX(i, i));
    }
    const std::string expectedReport = formatUnivariateReport(
        {"V(G)", "V(e)"}, priors, standardErrors, summary.vp1Estimate,
        std::sqrt(summary.vp1Variance), {"V(G)/Vp"}, hsqEstimate,
        hsqStandardError, false, 0.0, 0.0, true, fixedEffects,
        fixedStandardErrors, model.logLikelihood, false, 0.0, 0.0, 0, 0.0,
        sampleCount);

    Harness<Scalar> harness;
    harness.componentIndices = full;
    harness.componentsSparse = castSparse<Scalar>(sparse);
    harness.covariates = covariates.cast<Scalar>();
    harness.phenotype = phenotype.cast<Scalar>();
    harness.variableNames = {"V(G)", "V(e)"};
    harness.heritabilityNames = {"V(G)/Vp"};
    harness.sampleCount = sampleCount;
    harness.priorVariances = {0.90, 0.60};
    harness.withinFamily = true;
    harness.maxIterations = 1;
    harness.method = 1;
    harness.fixedVariance = true;
    harness.inversion = REMLInversion::Policy{0, 0, 0.01};
    harness.phenotypicVariance = 1.25;
    harness.secondPhenotypicVariance = 0.75;
    harness.predictRandomEffects = true;
    harness.estimateFixedEffects = true;
    harness.noLikelihoodRatioTest = true;
    harness.trait1 = REMLReport::CaseControl{false, 0.0, -1.0};
    harness.trait2 = REMLReport::CaseControl{false, 0.0, -1.0};
    fillIdentifiers(harness);
    harness.outputPrefix = work + "/scenario_f";

    const REMLAnalysis::Result<Scalar> result =
        REMLAnalysis::run(makeInput(harness));

    bool success = true;
    success = check(harness.components.empty(),
                    "F no longer starts with an empty dense component list") &&
              success;
    success = expectClose(result.variance, priors, tolerance,
                          "F sparse fixed variance") &&
              success;
    success = expectClose(harness.inverseV, model.inverseV, tolerance,
                          "F sparse inverse V") &&
              success;
    success = expectClose(harness.projection, model.projection, tolerance,
                          "F sparse projection") &&
              success;
    success = expectClose(harness.fixedEffects, fixedEffects, tolerance,
                          "F sparse fixed effects") &&
              success;
    success = check(harness.method == 1, "F within-family changed method") && success;
    if constexpr (std::is_same<Scalar, double>::value) {
        success = checkFile(harness.outputPrefix + ".hsq", expectedReport,
                            "F .hsq") &&
                  success;
        const std::string expectedIndividualFile = formatIndividualEffects(
            harness.familyIds, harness.individualIds, harness.keep, model.Py,
            priors, randomEffects);
        success = checkFile(harness.outputPrefix + ".indi.blp",
                            expectedIndividualFile, "F .indi.blp") &&
                  success;
    }
    return success;
}

struct BivariateFixture {
    int sampleCount = 20;
    int trait1Count = 10;
    int trait2Count = 10;
    std::vector<Eigen::MatrixXd> components;
    std::vector<int> fullIndices;
    Eigen::MatrixXd covariates;
    Eigen::VectorXd phenotype;
    std::vector<std::string> variableNames;
    std::vector<std::string> heritabilityNames;
    Eigen::VectorXd priors;
    VarianceLayoutOracle layout;
};

BivariateFixture makeBivariateFixture() {
    BivariateFixture fixture;
    const int n1 = fixture.trait1Count;
    const int n2 = fixture.trait2Count;
    const int numIndi = fixture.sampleCount;
    const Eigen::MatrixXd relationship = ar1(numIndi, 0.30);
    std::vector<int> trait1Rows;
    std::vector<int> trait2Rows;
    for (int i = 0; i < n1; i++) trait1Rows.push_back(i);
    for (int i = 0; i < n2; i++) trait2Rows.push_back(5 + i);

    fixture.components.assign(6, Eigen::MatrixXd::Zero(numIndi, numIndi));
    for (int i = 0; i < n1; i++) {
        for (int j = 0; j < n2; j++) {
            fixture.components[0](i, j) = relationship(trait1Rows[i], trait1Rows[j]);
            fixture.components[1](n1 + i, n1 + j) =
                relationship(trait2Rows[i], trait2Rows[j]);
            fixture.components[2](n1 + i, j) =
                relationship(trait2Rows[i], trait1Rows[j]);
            fixture.components[2](j, n1 + i) =
                relationship(trait1Rows[j], trait2Rows[i]);
            if (trait2Rows[i] == trait1Rows[j]) {
                fixture.components[5](n1 + i, j) = 1.0;
                fixture.components[5](j, n1 + i) = 1.0;
            }
        }
    }
    for (int i = 0; i < n1; i++) {
        fixture.components[3](i, i) = 1.0;
        fixture.components[4](n1 + i, n1 + i) = 1.0;
    }

    fixture.covariates = Eigen::MatrixXd::Zero(numIndi, 4);
    fixture.phenotype = Eigen::VectorXd::Zero(numIndi);
    for (int i = 0; i < n1; i++) {
        fixture.covariates(i, 0) = 1.0;
        fixture.covariates(i, 1) = std::cos(0.31 * i);
        fixture.phenotype[i] = std::sin(0.9 * i) + 0.3 * std::cos(0.2 * i);
    }
    for (int j = 0; j < n2; j++) {
        fixture.covariates(n1 + j, 2) = 1.0;
        fixture.covariates(n1 + j, 3) = std::cos(0.31 * j);
        fixture.phenotype[n1 + j] =
            std::cos(0.7 * j) + 0.2 * std::sin(0.4 * j);
    }
    fixture.fullIndices = {0, 1, 2, 3, 4, 5};
    fixture.variableNames = {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12", "V(e)_tr1",
                             "V(e)_tr2", "C(e)_tr12"};
    fixture.heritabilityNames = {"V(G)/Vp_tr1", "V(G)/Vp_tr2"};
    fixture.priors =
        (Eigen::VectorXd(6) << 0.70, 0.60, 0.25, 0.50, 0.40, 0.20).finished();
    fixture.layout.trait1 = {0, 3};
    fixture.layout.trait2 = {1, 4};
    fixture.layout.covariance = {2, 5};
    return fixture;
}

template <typename Scalar>
bool testBivariateFixedCorrelation(const std::string& work) {
    const BivariateFixture fixture = makeBivariateFixture();
    const int numIndi = fixture.sampleCount;
    const double tolerance = toleranceFor<Scalar>();
    const DenseModel fullModel = buildDenseModel(
        fixture.components, fixture.fullIndices, fixture.covariates,
        fixture.phenotype, fixture.priors);
    const Eigen::MatrixXd average = averageInformation(
        fullModel.projection, fixture.components, fixture.fullIndices,
        fullModel.Py);
    Eigen::LLT<Eigen::MatrixXd> averageDecomposition(average);
    if (!check(averageDecomposition.info() == Eigen::Success,
               "C average information is not positive definite")) {
        return false;
    }
    const Eigen::MatrixXd fullInformation = averageDecomposition.solve(
        Eigen::MatrixXd::Identity(6, 6));

    const std::vector<int> reducedIndices = {0, 1, 3, 4, 5};
    Eigen::VectorXd reducedVariance(5);
    for (int i = 0; i < 5; i++) {
        reducedVariance[i] = std::fabs(fixture.priors[reducedIndices[i]]);
    }
    const double fixedValue = 0.45;
    std::vector<Eigen::MatrixXd> fixedComponents = fixture.components;
    fixedComponents[0] = fixture.components[0] + fixture.components[2] * (0.5 * fixedValue * std::sqrt(reducedVariance[1] / reducedVariance[0]));
    fixedComponents[1] = fixture.components[1] + fixture.components[2] * (0.5 * fixedValue * std::sqrt(reducedVariance[0] / reducedVariance[1]));
    const DenseModel fixedModel = buildDenseModel(
        fixedComponents, reducedIndices, fixture.covariates,
        fixture.phenotype, reducedVariance);
    bool success = true;
    success = check((fullModel.inverseV - fixedModel.inverseV).norm() > 1e-3 * std::max(1.0, fullModel.inverseV.norm()),
                    "C full and fixed-correlation inverse V cannot be distinguished") &&
              success;

    const double likelihoodRatio = std::max(
        0.0, 2.0 * (fullModel.logLikelihood - fixedModel.logLikelihood));
    const double pValue =
        0.5 * Distributions::chiSquareUpper(1.0, likelihoodRatio);

    const SummaryOracle summary =
        buildSummaryOracle(fixture.priors, fullInformation, fixture.layout);
    Eigen::VectorXd standardErrors(6);
    for (int i = 0; i < 6; i++) {
        standardErrors[i] = std::sqrt(fullInformation(i, i));
    }
    std::vector<double> heritabilityEstimate;
    std::vector<double> heritabilityStandardError;
    for (int i = 0; i < 1; i++) {
        const int trait1 = fixture.layout.trait1[i];
        const int trait2 = fixture.layout.trait2[i];
        heritabilityEstimate.push_back(summary.hsqEstimate[trait1]);
        heritabilityStandardError.push_back(
            std::sqrt(summary.hsqVariance[trait1]));
        heritabilityEstimate.push_back(summary.hsqEstimate[trait2]);
        heritabilityStandardError.push_back(
            std::sqrt(summary.hsqVariance[trait2]));
    }
    const Eigen::VectorXd fixedEffects = fullModel.inverseXtVX * (fullModel.inverseVX.transpose() * fixture.phenotype);
    Eigen::VectorXd fixedStandardErrors(4);
    for (int i = 0; i < 4; i++) {
        fixedStandardErrors[i] = std::sqrt(fullModel.inverseXtVX(i, i));
    }
    const CorrelationOracle correlation = buildCorrelationOracle(
        fixture.priors, fullInformation, fixture.layout);
    const std::vector<double> fixedValues = {fixedValue};
    const std::string expectedReport = formatBivariateReport(
        fixture.variableNames, fixture.priors, standardErrors,
        summary.vp1Estimate, std::sqrt(summary.vp1Variance),
        summary.vp2Estimate, std::sqrt(summary.vp2Variance),
        fixture.heritabilityNames, heritabilityEstimate,
        heritabilityStandardError, correlation, fullModel.logLikelihood, true,
        fixedModel.logLikelihood, fixedValues, likelihoodRatio, pValue, numIndi, true,
        fixedEffects, fixedStandardErrors);

    Eigen::MatrixXd uFull(numIndi, 6);
    for (int j = 0; j < 6; j++) {
        uFull.col(j) = fixture.components[j] * fullModel.Py * fixture.priors[j];
    }

    std::vector<SparseD> sparseComponents;
    for (const Eigen::MatrixXd& component : fixture.components) {
        sparseComponents.push_back(toSparse(component));
    }

    Harness<Scalar> harness;
    harness.componentsSparse = castSparse<Scalar>(sparseComponents);
    harness.componentIndices = fixture.fullIndices;
    harness.covariates = fixture.covariates.cast<Scalar>();
    harness.phenotype = fixture.phenotype.cast<Scalar>();
    harness.variableNames = fixture.variableNames;
    harness.heritabilityNames = fixture.heritabilityNames;
    harness.sampleCount = numIndi;
    harness.priorVariances.assign(fixture.priors.data(),
                                  fixture.priors.data() + fixture.priors.size());
    harness.bivariate = true;
    harness.layout = {fixture.layout.trait1, fixture.layout.trait2,
                      fixture.layout.covariance};
    harness.fixedCorrelationValues = {0.45, 0.60};
    harness.maxIterations = 1;
    harness.method = 0;
    harness.fixedVariance = true;
    harness.inversion = REMLInversion::Policy{0, 0, 0.01};
    harness.phenotypicVariance = 1.25;
    harness.secondPhenotypicVariance = 0.75;
    harness.predictRandomEffects = true;
    harness.estimateFixedEffects = true;
    harness.noLikelihoodRatioTest = true;
    harness.trait1 = REMLReport::CaseControl{false, 0.0, -1.0};
    harness.trait2 = REMLReport::CaseControl{false, 0.0, -1.0};
    fillIdentifiers(harness);
    harness.outputPrefix = work + "/scenario_c";

    const REMLAnalysis::Result<Scalar> result =
        REMLAnalysis::run(makeInput(harness));

    success = check(harness.components.empty(),
                    "C bivariate run needed the dense component list") &&
              success;
    success = check(harness.phenotypicVariance == 1.25,
                    "C bivariate run recomputed the phenotypic variance") &&
              success;
    success = check(harness.secondPhenotypicVariance == 0.75,
                    "C bivariate run changed the second phenotypic variance") &&
              success;
    success = expectClose(result.variance, fixture.priors, tolerance,
                          "C returned full variance") &&
              success;
    success = expectClose(harness.inverseV, fixedModel.inverseV, tolerance,
                          "C final inverse V is not the fixed-correlation state") &&
              success;
    success = expectClose(harness.projection, fixedModel.projection, tolerance,
                          "C final projection is not the fixed-correlation state") &&
              success;
    success = expectClose(harness.fixedEffects, fixedEffects, tolerance,
                          "C full fixed effects") &&
              success;
    success = check(harness.method == 2,
                    "C fixed-correlation run did not leave method 2") &&
              success;
    success = check(harness.fixedCorrelationValues.size() == 1 && std::fabs(harness.fixedCorrelationValues[0] - 0.45) < 1e-12,
                    "C did not truncate the excess fixed values") &&
              success;
    success = check(harness.previousLayout == harness.layout,
                    "C changed the full bivariate layout") &&
              success;

    for (int i = 0; i < 6; i++) {
        const Eigen::MatrixXd actual =
            denseSparse<Scalar>(harness.componentsSparse[i]);
        const Eigen::MatrixXd expected = i < 2 ? fixedComponents[i]
                                               : fixture.components[i];
        success = expectClose(actual, expected, tolerance,
                              "C live sparse component") &&
                  success;
        const Eigen::MatrixXd snapshot =
            denseSparse<Scalar>(harness.originalComponentsSparse[i]);
        success = expectClose(snapshot, fixture.components[i], tolerance,
                              "C original sparse snapshot") &&
                  success;
    }

    if constexpr (std::is_same<Scalar, double>::value) {
        success = checkFile(harness.outputPrefix + ".hsq", expectedReport,
                            "C .hsq") &&
                  success;
        const std::string expectedIndividualFile = formatIndividualEffects(
            harness.familyIds, harness.individualIds, harness.keep,
            fullModel.Py, fixture.priors, uFull);
        success = checkFile(harness.outputPrefix + ".indi.blp",
                            expectedIndividualFile, "C .indi.blp") &&
                  success;
    }
    return success;
}

} // namespace

int main() {
    const std::string work = makeWorkDirectory();
    bool success = true;
    success = testDenseFullAndReduced<float>(work, false) && success;
    success = testDenseFullAndReduced<double>(work, false) && success;
    success = testDenseFullAndReduced<float>(work, true) && success;
    success = testDenseFullAndReduced<double>(work, true) && success;
    success = testAssociationOnly<float>(work) && success;
    success = testAssociationOnly<double>(work) && success;
    success = testStickyInformationFlag<float>(work) && success;
    success = testStickyInformationFlag<double>(work) && success;
    success = testWithinFamilySparse<float>(work) && success;
    success = testWithinFamilySparse<double>(work) && success;
    success = testBivariateFixedCorrelation<float>(work) && success;
    success = testBivariateFixedCorrelation<double>(work) && success;
    if (success) std::filesystem::remove_all(work);
    if (!success) {
        std::cerr << "analysis.reml_analysis failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_analysis passed" << std::endl;
    return 0;
}
