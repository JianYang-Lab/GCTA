#include "analysis/reml/UnivariateREMLWorkflow.h"

#include "analysis/grm/DenseGRM.h"
#include "analysis/grm/GRMAlignment.h"
#include "analysis/grm/GRMManipulation.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/reml/REMLAnalysis.h"
#include "analysis/reml/REMLBending.h"
#include "analysis/reml/REMLCaseControl.h"
#include "analysis/reml/REMLComponentNames.h"
#include "analysis/reml/REMLDesign.h"
#include "analysis/reml/REMLDiagonal.h"
#include "analysis/reml/REMLEnvironment.h"
#include "analysis/reml/REMLInput.h"
#include "analysis/reml/REMLReducedModel.h"
#include "analysis/reml/REMLReport.h"
#include "analysis/reml/REMLResidual.h"
#include "analysis/reml/REMLSampleLayout.h"
#include "analysis/reml/WithinFamilyREML.h"

#include "individual/IdMap.h"
#include "individual/formats/AnnotationFile.h"
#include "individual/formats/IdList.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <cstddef>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

template <typename Scalar>
using Matrix = REMLAnalysis::Matrix<Scalar>;
template <typename Scalar>
using Vector = REMLAnalysis::Vector<Scalar>;

// The legacy fit held the GRM, its counts and the sample bookkeeping in gcta
// members; the driver keeps the same live state locally.
template <typename Scalar>
struct State {
    GRMMerge::Samples samples;
    std::vector<int> sex;
    std::vector<std::string> grmIds;
    Matrix<Scalar> grm;
    Eigen::MatrixXf counts;
};

// The legacy reader initialized sex only when it also initialized the IDs, and
// the univariate fit cleared the counts once the single-GRM steps were done.
template <typename Scalar>
void readGrmIds(const std::string& grmFile, bool outIdLog, State<Scalar>& state) {
    const bool initialize = state.samples.idMap.empty();
    GRMMerge::IdFile ids = GRMMerge::readIds(grmFile, outIdLog, state.samples);
    if (initialize) state.sex.resize(state.samples.familyIds.size());
    state.grmIds = std::move(ids.ids);
}

template <typename Scalar>
void readGrm(const UnivariateREMLWorkflow::Options& options,
             const std::string& grmFile, bool outIdLog, bool dontReadCounts,
             State<Scalar>& state) {
    readGrmIds(grmFile, outIdLog, state);
    DenseGRM::MatrixData data = DenseGRM::read(
        grmFile, static_cast<int>(state.grmIds.size()), options.inputBinary,
        dontReadCounts, options.withinFamily);
    // The reader returns a double matrix; the legacy assignment stored it in the
    // eigen matrix, which is float in single-precision builds.
    state.grm = data.matrix.cast<Scalar>();
    if (!dontReadCounts) state.counts = std::move(data.counts);
}

std::vector<std::string> readIndividualIds(const std::string& filename) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    std::vector<std::string> ids = IdList::readIndividualList(input);
    input.close();
    return ids;
}

void keepIndividuals(const UnivariateREMLWorkflow::Options& options,
                     GRMMerge::Samples& samples) {
    if (options.keepFile.empty()) return;

    const std::vector<std::string> ids = readIndividualIds(options.keepFile);
    keep_id_map(ids, samples.idMap, samples.keep);
    LOGGER << samples.keep.size() << " individuals are kept from ["
           << options.keepFile << "]." << std::endl;
}

void removeIndividuals(const UnivariateREMLWorkflow::Options& options,
                       GRMMerge::Samples& samples) {
    if (options.removeFile.empty()) return;

    const std::vector<std::string> ids = readIndividualIds(options.removeFile);
    const std::size_t previous = samples.keep.size();
    remove_id_map(ids, samples.idMap, samples.keep);
    LOGGER << previous - samples.keep.size() << " individuals are removed from ["
           << options.removeFile << "] and there are " << samples.keep.size()
           << " individuals remaining." << std::endl;
}

// The legacy phenotype reader replaced an empty sample map with the phenotype
// rows, so an empty GRM intersection must fall back to the same order.
void adoptPhenotypes(GRMMerge::Samples& samples,
                     const REMLInput::Phenotypes& phenotypes) {
    if (!samples.idMap.empty()) return;

    samples.familyIds = phenotypes.familyIds;
    samples.individualIds = phenotypes.individualIds;
    samples.keep.resize(samples.familyIds.size());
    samples.idMap.clear();
    int previous = 0;
    const int numFamilyIds = static_cast<int>(samples.familyIds.size());
    for (int i = 0; i < numFamilyIds; i++) {
        samples.keep[i] = i;
        samples.idMap.insert(std::pair<std::string, int>(
            samples.familyIds[i] + ":" + samples.individualIds[i], i));
        if (previous == static_cast<int>(samples.idMap.size())) {
            LOGGER.e(0, "Duplicate individual ID found: \"" + samples.familyIds[i] +
                            "\t" + samples.individualIds[i] + "\".");
        }
        previous = samples.idMap.size();
    }
}

template <typename Scalar>
void pruneCorrelatedSamples(double cutoff, State<Scalar>& state) {
    LOGGER << "Pruning the GRM with a cutoff of " << cutoff << " ..." << std::endl;
    const std::vector<std::string> removed = GRMManipulation::correlatedSamples(
        state.grm, state.samples.keep, state.samples.familyIds,
        state.samples.individualIds, cutoff);
    remove_id_map(removed, state.samples.idMap, state.samples.keep);
    LOGGER << "After pruning the GRM, there are " << state.samples.keep.size()
           << " individuals (" << removed.size() << " individuals removed)."
           << std::endl;
}

template <typename Scalar>
void updateSex(const std::string& filename, State<Scalar>& state) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    LOGGER << "Reading sex information from [" << filename << "]." << std::endl;
    const int updated = AnnotationFile::readSexCodes(
        input, state.samples.idMap, state.samples.keep,
        static_cast<int>(state.samples.familyIds.size()), state.sex, filename);
    input.close();
    LOGGER << "Sex information for " << updated
           << " individuals are update from [" << filename << "]." << std::endl;
}

template <typename Scalar>
void adjustGrm(double factor, State<Scalar>& state) {
    LOGGER << "Adjusting the GRM for sampling errors ..." << std::endl;
    GRMManipulation::adjust(state.grm, state.counts, state.samples.keep, factor);
}

template <typename Scalar>
void dosageCompensate(int mode, State<Scalar>& state) {
    LOGGER << "Parameterizing the GRM under the assumption of ";
    if (mode == 1) LOGGER << "full dosage compensation ..." << std::endl;
    else if (mode == 0) LOGGER << "no dosage compensation ..." << std::endl;
    GRMManipulation::dosageCompensate(state.grm, state.samples.keep, state.sex,
                                      mode);
}

template <typename Scalar>
void runImpl(const UnivariateREMLWorkflow::Options& options) {
    const bool singleGrm = !options.multiGrm && !options.grmFile.empty();
    const bool quantitativeCovariate = !options.quantitativeCovariateFile.empty();
    const bool discreteCovariate = !options.covariateFile.empty();
    const bool quantitativeEnvironment =
        !options.quantitativeEnvironmentFile.empty();
    const bool categoricalEnvironment = !options.environmentFile.empty();
    const bool adjustGrmCounts = options.adjustmentFactor > -1.0;

    State<Scalar> state;
    std::vector<std::string> grmFiles;

    if (singleGrm) {
        readGrm(options, options.grmFile, true, !adjustGrmCounts, state);
        keep_id_map(state.grmIds, state.samples.idMap, state.samples.keep);
        grmFiles.push_back(options.grmFile);
    } else if (options.multiGrm) {
        grmFiles = GRMMerge::readFileList(options.grmFile, false);
        for (const std::string& grmFile : grmFiles) {
            readGrmIds(grmFile, false, state);
            keep_id_map(state.grmIds, state.samples.idMap, state.samples.keep);
        }
    }

    const REMLInput::Phenotypes phenotypes = REMLInput::readPhenotypes(
        options.phenotypeFile, options.selectedTrait);
    adoptPhenotypes(state.samples, phenotypes);
    keep_id_map(phenotypes.rows.ids, state.samples.idMap, state.samples.keep);

    REMLInput::Rows quantitativeCovariates;
    int quantitativeCovariateCount = 0;
    if (quantitativeCovariate) {
        quantitativeCovariateCount = REMLInput::readCovariates(
            options.quantitativeCovariateFile, quantitativeCovariates, true);
        keep_id_map(quantitativeCovariates.ids, state.samples.idMap,
                    state.samples.keep);
    }

    REMLInput::Rows discreteCovariates;
    int discreteCovariateCount = 0;
    if (discreteCovariate) {
        discreteCovariateCount = REMLInput::readCovariates(
            options.covariateFile, discreteCovariates, false);
        keep_id_map(discreteCovariates.ids, state.samples.idMap,
                    state.samples.keep);
    }

    REMLInput::Rows quantitativeEnvironments;
    int quantitativeEnvironmentCount = 0;
    if (quantitativeEnvironment) {
        quantitativeEnvironmentCount = REMLInput::readEnvironmentalFactors(
            options.quantitativeEnvironmentFile, quantitativeEnvironments, true);
        keep_id_map(quantitativeEnvironments.ids, state.samples.idMap,
                    state.samples.keep);
    }

    REMLInput::Rows categoricalEnvironments;
    int categoricalEnvironmentCount = 0;
    if (categoricalEnvironment) {
        categoricalEnvironmentCount = REMLInput::readEnvironmentalFactors(
            options.environmentFile, categoricalEnvironments, false);
        keep_id_map(categoricalEnvironments.ids, state.samples.idMap,
                    state.samples.keep);
    }

    REMLInput::Weights weightData;
    if (!options.weightFile.empty()) {
        weightData = REMLInput::readWeights(options.weightFile);
        keep_id_map(weightData.ids, state.samples.idMap, state.samples.keep);
    }

    if (!options.associationOnly) {
        keepIndividuals(options, state.samples);
        removeIndividuals(options, state.samples);
    }

    if (singleGrm) {
        if (options.cutoff > -1.0) pruneCorrelatedSamples(options.cutoff, state);
        if (!options.sexFile.empty()) updateSex(options.sexFile, state);
        if (adjustGrmCounts) adjustGrm(options.adjustmentFactor, state);
        if (options.dosageCompensation > -1) {
            dosageCompensate(options.dosageCompensation, state);
        }
        state.counts.resize(0, 0);
    }

    REMLSampleLayout::Layout<Scalar> layout =
        REMLSampleLayout::alignPhenotype<Scalar>(
            state.samples.familyIds, state.samples.individualIds,
            state.samples.keep, phenotypes.rows.ids, phenotypes.rows.values,
            options.selectedTrait);
    const auto sampleCount = static_cast<int>(state.samples.keep.size());
    if (sampleCount < 1) LOGGER.e(0, "no individual is in common among the input files.");
    std::vector<std::string> commonIds = std::move(layout.ids);
    std::map<std::string, int> commonIdRows = std::move(layout.idRows);
    Vector<Scalar> phenotype = std::move(layout.phenotype);

    double caseProportion = 0.0;
    const bool caseControl =
        REMLCaseControl::classify(phenotype, false, caseProportion);
    LOGGER << std::endl;
    if (caseControl) {
        if (!options.associationOnly && options.prevalence < -1.0) {
            LOGGER << "Note: you can specify the disease prevalence by the option --prevalence so that GCTA can transform the variance explained to the underlying liability scale." << std::endl;
        }
    }

    int pos = 0;
    std::vector<int> drop = options.reducedComponentDrop;
    std::vector<int> componentIndices;
    std::vector<int> reducedComponentIndices;
    std::vector<Matrix<Scalar>> components;

    if (singleGrm) {
        componentIndices = REMLEnvironment::componentIndices(
            1, quantitativeEnvironmentCount, categoricalEnvironmentCount);
        if (!options.noLikelihoodRatioTest) {
            reducedComponentIndices =
                REMLReducedModel::selectComponents(componentIndices, drop);
        }
        components.resize(componentIndices.size());
        std::vector<int> kp;
        if (options.associationOnly) lookupIndices(commonIds, state.grmIds, kp);
        else kp = state.samples.keep;
        components[0] = GRMAlignment::copyMatrix<Scalar>(state.grm, kp);
        if (options.unitDiagonal) {
            REMLDiagonal::normalizeToUnitDiagonal(components[0]);
        }
        pos++;
        state.grm.resize(0, 0);
    } else if (options.multiGrm) {
        if (!options.sexFile.empty()) updateSex(options.sexFile, state);
        componentIndices = REMLEnvironment::componentIndices(
            static_cast<int>(grmFiles.size()), quantitativeEnvironmentCount,
            categoricalEnvironmentCount);
        if (!options.noLikelihoodRatioTest) {
            reducedComponentIndices =
                REMLReducedModel::selectComponents(componentIndices, drop);
        }
        components.resize(componentIndices.size());
        LOGGER << "There are " << grmFiles.size()
               << " GRM file names specified in the file [" << options.grmFile
               << "]." << std::endl;
        std::vector<int> kp;
        const int numGrmFiles = static_cast<int>(grmFiles.size());
        for (int i = 0; i < numGrmFiles; i++, pos++) {
            LOGGER << "Reading the GRM from the " << i + 1 << "th file ..."
                   << std::endl;
            readGrm(options, grmFiles[i], true, !adjustGrmCounts, state);
            if (adjustGrmCounts) adjustGrm(options.adjustmentFactor, state);
            if (options.dosageCompensation > -1) {
                dosageCompensate(options.dosageCompensation, state);
            }
            lookupIndices(commonIds, state.grmIds, kp);
            components[pos] = GRMAlignment::alignMatrix<Scalar>(state.grm, kp);
            if (options.unitDiagonal) {
                REMLDiagonal::normalizeToUnitDiagonal(components[pos]);
            }
        }
        state.counts.resize(0, 0);
        state.grm.resize(0, 0);
    } else {
        componentIndices.push_back(0);
        components.resize(1);
    }

    const int residualIndex = static_cast<int>(componentIndices.size()) - 1;
    components[residualIndex] = Matrix<Scalar>::Identity(sampleCount, sampleCount);
    if (!options.weightFile.empty()) {
        REMLResidual::applyWeights(components[residualIndex], commonIdRows,
                                   weightData.ids, weightData.values);
    }

    REMLEnvironment::Factors<Scalar> environment =
        REMLEnvironment::alignFactors<Scalar>(
            sampleCount, commonIdRows, quantitativeEnvironment,
            quantitativeEnvironmentCount, quantitativeEnvironments.ids,
            quantitativeEnvironments.values, categoricalEnvironment,
            categoricalEnvironmentCount, categoricalEnvironments.ids,
            categoricalEnvironments.values);
    REMLEnvironment::appendInteractions<Scalar>(
        components, static_cast<int>(grmFiles.size()), environment);

    REMLDesign::Design<Scalar> design = REMLDesign::constructDesign<Scalar>(
        sampleCount, commonIdRows, quantitativeCovariate,
        quantitativeCovariateCount, quantitativeCovariates.ids,
        quantitativeCovariates.values, discreteCovariate,
        discreteCovariateCount, discreteCovariates.ids,
        discreteCovariates.values, environment.categorical,
        environment.quantitative);

    std::vector<std::string> variableNames;
    std::vector<std::string> heritabilityNames;
    REMLComponentNames::appendUnivariate(
        variableNames, heritabilityNames, static_cast<int>(grmFiles.size()),
        quantitativeEnvironmentCount, categoricalEnvironmentCount);

    LOGGER << sampleCount << " individuals are in common in these files."
           << std::endl;

    REMLAnalysis::Components<Scalar> sparseComponents;
    if (options.withinFamily) {
        WithinFamilyREML::sparsify(
            components, sparseComponents, componentIndices, sampleCount);
        components.clear();
    }

    Matrix<Scalar> inverseV;
    Matrix<Scalar> projection;
    if (options.bending) {
        REMLBending::bendComponents(
            components, componentIndices, options.inversion.diagonalMultiplier,
            inverseV, projection);
    }

    double phenotypicVariance = 0.0;
    int method = options.remlMethod;
    bool informationNotInvertible = false;
    int vInverseMethod = 0;
    REMLAnalysis::Components<Scalar> originalComponentsSparse;
    std::vector<std::vector<int>> componentLayout;
    std::vector<std::vector<int>> previousLayout;
    std::vector<double> fixedCorrelationValues;
    Vector<Scalar> fixedEffects;

    const REMLAnalysis::Input<Scalar> input{
        components, componentIndices, reducedComponentIndices, design.matrix,
        phenotype, variableNames, heritabilityNames, sampleCount,
        phenotypicVariance, 0.0, options.priorProportions, options.priorVariances,
        false, options.withinFamily, false, false, options.maxIterations,
        options.fixedVariance, options.forceConverge, options.noConverge,
        options.allowConstrainedRun, options.inversion, inverseV, projection,
        method, informationNotInvertible, vInverseMethod, sparseComponents,
        originalComponentsSparse, componentLayout, previousLayout,
        fixedCorrelationValues, options.predictRandomEffects,
        options.estimateFixedEffects, options.estimateFixedEffectVariance,
        options.noConstraint, options.noLikelihoodRatioTest, options.associationOnly,
        options.associationOnly ? false : options.crossValidation, fixedEffects,
        REMLReport::CaseControl{caseControl, caseProportion, options.prevalence},
        REMLReport::CaseControl{false, 0.0, -2.0},
        state.samples.familyIds, state.samples.individualIds, state.samples.keep,
        options.outputPrefix};
    REMLAnalysis::run(input);
}

} // namespace

void UnivariateREMLWorkflow::run(const Options& options) {
#ifdef SINGLE_PRECISION
    runImpl<float>(options);
#else
    runImpl<double>(options);
#endif
}
