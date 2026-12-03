#include "analysis/reml/BivariateREMLWorkflow.h"

#include "analysis/reml/BivariateREML.h"
#include "analysis/grm/DenseGRM.h"
#include "analysis/grm/GRMManipulation.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/reml/REMLAnalysis.h"
#include "analysis/reml/REMLCaseControl.h"
#include "analysis/reml/REMLComponentNames.h"
#include "analysis/reml/REMLDesign.h"
#include "analysis/reml/REMLInput.h"
#include "analysis/reml/REMLReport.h"
#include "analysis/reml/REMLSampleLayout.h"

#include "individual/IdMap.h"
#include "individual/formats/AnnotationFile.h"
#include "individual/formats/IdList.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <cstddef>
#include <fstream>
#include <map>
#include <optional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

template <typename Scalar>
using Matrix = BivariateREML::Matrix<Scalar>;
template <typename Scalar>
using Vector = BivariateREML::Vector<Scalar>;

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
// the bivariate fit cleared the counts once the single-GRM steps were done.
template <typename Scalar>
void readGrmIds(const std::string& grmFile, bool outIdLog, State<Scalar>& state) {
    const bool initialize = state.samples.idMap.empty();
    GRMMerge::IdFile ids = GRMMerge::readIds(grmFile, outIdLog, state.samples);
    if (initialize) state.sex.resize(state.samples.familyIds.size());
    state.grmIds = std::move(ids.ids);
}

template <typename Scalar>
void readGrm(const BivariateREMLWorkflow::Options& options,
             const std::string& grmFile, bool outIdLog, bool dontReadCounts,
             State<Scalar>& state) {
    readGrmIds(grmFile, outIdLog, state);
    DenseGRM::MatrixData data = DenseGRM::read(
        grmFile, static_cast<int>(state.grmIds.size()), options.inputBinary,
        dontReadCounts, false);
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

void keepIndividuals(const BivariateREMLWorkflow::Options& options,
                     GRMMerge::Samples& samples) {
    if (options.keepFile.empty()) return;

    const std::vector<std::string> ids = readIndividualIds(options.keepFile);
    keep_id_map(ids, samples.idMap, samples.keep);
    LOGGER << samples.keep.size() << " individuals are kept from ["
           << options.keepFile << "]." << std::endl;
}

void removeIndividuals(const BivariateREMLWorkflow::Options& options,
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
void runImpl(const BivariateREMLWorkflow::Options& options) {
    const bool singleGrm = !options.multiGrm && !options.grmFile.empty();
    const bool quantitativeCovariate = !options.quantitativeCovariateFile.empty();
    const bool discreteCovariate = !options.covariateFile.empty();
    const bool adjustGrmCounts = options.adjustmentFactor > -1.0;

    State<Scalar> state;
    std::vector<std::string> grmFiles;

    if (singleGrm) {
        readGrm(options, options.grmFile, true, !adjustGrmCounts, state);
        keep_id_map(state.grmIds, state.samples.idMap, state.samples.keep);
        grmFiles.push_back(options.grmFile);
    } else if (options.multiGrm) {
        grmFiles = GRMMerge::readFileList(options.grmFile, false);
        int lastSampleCount = 0;
        const int numGrmFiles = static_cast<int>(grmFiles.size());
        for (int i = 0; i < numGrmFiles; i++) {
            readGrmIds(grmFiles[i], false, state);
            if (i > 0 && static_cast<int>(state.grmIds.size()) != lastSampleCount) {
                LOGGER.e(0, "bivariate REML can't handle multiple GRMs with different sample sizes. \n"
                            "Please use GRMs in same samples");
            }
            lastSampleCount = static_cast<int>(state.grmIds.size());
            keep_id_map(state.grmIds, state.samples.idMap, state.samples.keep);
        }
    }

    const REMLInput::Phenotypes phenotypes = REMLInput::readPhenotypes(
        options.phenotypeFile, options.selectedTrait,
        std::optional<int>(options.secondTrait));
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

    keepIndividuals(options, state.samples);
    removeIndividuals(options, state.samples);

    if (singleGrm) {
        if (options.cutoff > -1.0) pruneCorrelatedSamples(options.cutoff, state);
        if (!options.sexFile.empty()) updateSex(options.sexFile, state);
        if (adjustGrmCounts) adjustGrm(options.adjustmentFactor, state);
        if (options.dosageCompensation > -1) {
            dosageCompensate(options.dosageCompensation, state);
        }
        state.counts.resize(0, 0);
    }

    REMLSampleLayout::SampleMap sampleMap = REMLSampleLayout::makeSampleMap(
        state.samples.familyIds, state.samples.individualIds, state.samples.keep);
    std::vector<std::string> uniIds = std::move(sampleMap.ids);
    std::map<std::string, int> uniIdMap = std::move(sampleMap.idRows);
    const auto keepCount = static_cast<int>(state.samples.keep.size());
    if (keepCount < 1) LOGGER.e(0, "no individuals are in common among the input files.");
    LOGGER.i(0, std::to_string(keepCount) + " individuals are in common in these files.");

    REMLSampleLayout::BivariateLayout<Scalar> bivariate =
        REMLSampleLayout::alignBivariate<Scalar>(
            uniIdMap, keepCount, phenotypes.rows.ids, phenotypes.rows.values,
            options.selectedTrait, options.secondTrait,
            options.ignoreResidualCovariance);
    const int n1 = bivariate.n1;
    const int n2 = bivariate.n2;
    std::vector<int> nms1 = std::move(bivariate.nms1);
    std::vector<int> nms2 = std::move(bivariate.nms2);
    const int sampleCount = n1 + n2;
    Vector<Scalar> phenotype = std::move(bivariate.phenotype);
    double phenotypicVariance = bivariate.ySsq;
    const double secondPhenotypicVariance = bivariate.y2Ssq;
    const bool ignoreResidualCovariance = bivariate.ignoreCe;

    double caseProportion1 = 0.0;
    double caseProportion2 = 0.0;
    double prevalence1 = options.prevalence;
    double prevalence2 = options.secondPrevalence;
    const Vector<Scalar> trait1 = phenotype.segment(0, n1);
    const Vector<Scalar> trait2 = phenotype.segment(n1, n2);
    const bool caseControl1 =
        REMLCaseControl::classify(trait1, true, caseProportion1);
    if (caseControl1) LOGGER << "for trait #1" << std::endl;
    else prevalence1 = -1.0;
    const bool caseControl2 =
        REMLCaseControl::classify(trait2, true, caseProportion2);
    if (caseControl2) LOGGER << "for trait #2" << std::endl;
    else prevalence2 = -1.0;
    if ((caseControl1 && prevalence1 < -1) || (caseControl2 && prevalence2 < -1)) {
        LOGGER << "Note: we can specify the disease prevalence by the option --reml-bivar-prevalence so that GCTA can transform the variance explained to the underlying liability scale." << std::endl;
    }

    int pos = 0;
    std::vector<std::vector<int>> bivariatePositions(3);
    BivariateREML::ComponentPlan plan;
    std::vector<int> componentIndices;
    BivariateREML::Components<Scalar> components;

    if (singleGrm) {
        plan = BivariateREML::makeComponentPlan(
            1, n1, n2, ignoreResidualCovariance);
        componentIndices = plan.componentIndices;
        BivariateREML::reserveComponents(components, plan);

        bivariatePositions[0].push_back(plan.correlation.trait1[0]);
        bivariatePositions[1].push_back(plan.correlation.trait2[0]);
        bivariatePositions[2].push_back(plan.correlation.covariance[0]);
        BivariateREML::fillGeneticComponents(
            state.grm, state.samples.keep, state.samples.keep, nms1, nms2, n1,
            n2, components, pos);
        pos += 3;

        state.grm.resize(0, 0);
    } else if (options.multiGrm) {
        if (!options.sexFile.empty()) updateSex(options.sexFile, state);
        plan = BivariateREML::makeComponentPlan(
            static_cast<int>(grmFiles.size()), n1, n2,
            ignoreResidualCovariance);
        componentIndices = plan.componentIndices;
        BivariateREML::reserveComponents(components, plan);

        LOGGER << "There are " << grmFiles.size()
               << " GRM file names specified in the file [" + options.grmFile
               << "]." << std::endl;
        std::vector<int> grmKeep;
        const int numGrmFiles = static_cast<int>(grmFiles.size());
        for (int k = 0; k < numGrmFiles; k++) {
            LOGGER << "Reading the GRM from the " << k + 1 << "th file ..."
                   << std::endl;
            readGrm(options, grmFiles[k], true, !adjustGrmCounts, state);
            if (adjustGrmCounts) adjustGrm(options.adjustmentFactor, state);
            if (options.dosageCompensation > -1) {
                dosageCompensate(options.dosageCompensation, state);
            }
            lookupIndices(uniIds, state.grmIds, grmKeep);

            bivariatePositions[0].push_back(plan.correlation.trait1[k]);
            bivariatePositions[1].push_back(plan.correlation.trait2[k]);
            bivariatePositions[2].push_back(plan.correlation.covariance[k]);
            BivariateREML::fillGeneticComponents(
                state.grm, grmKeep, state.samples.keep, nms1, nms2, n1, n2,
                components, pos);
            pos += 3;
        }
        state.counts.resize(0, 0);
        state.grm.resize(0, 0);
    }

    bivariatePositions[0].push_back(plan.correlation.trait1.back());
    bivariatePositions[1].push_back(plan.correlation.trait2.back());
    if (!ignoreResidualCovariance) {
        bivariatePositions[2].push_back(plan.correlation.covariance.back());
    }
    BivariateREML::fillResidualComponents(
        nms1, nms2, n1, n2, ignoreResidualCovariance, components, pos);

    std::vector<Matrix<Scalar>> environmentalFactors;
    Matrix<Scalar> quantitativeEnvironment;
    LOGGER << "Constructing the covariances" << std::endl;
    REMLDesign::Design<Scalar> design = REMLDesign::constructDesign<Scalar>(
        keepCount, uniIdMap, quantitativeCovariate, quantitativeCovariateCount,
        quantitativeCovariates.ids, quantitativeCovariates.values,
        discreteCovariate, discreteCovariateCount, discreteCovariates.ids,
        discreteCovariates.values, environmentalFactors,
        quantitativeEnvironment);
    Matrix<Scalar> covariates =
        BivariateREML::stackDesign(design.matrix, nms1, nms2, n1, n2);

    std::vector<std::string> variableNames;
    std::vector<std::string> heritabilityNames;
    REMLComponentNames::appendBivariate(
        variableNames, heritabilityNames, static_cast<int>(grmFiles.size()),
        !ignoreResidualCovariance);

    std::vector<Matrix<Scalar>> denseComponents;
    std::vector<int> reducedComponentIndices;
    Matrix<Scalar> inverseV;
    Matrix<Scalar> projection;
    int method = options.remlMethod;
    bool informationNotInvertible = false;
    int vInverseMethod = 0;
    BivariateREML::Components<Scalar> originalComponents;
    std::vector<std::vector<int>> previousPositions;
    std::vector<double> fixedCorrelationValues = options.fixedCorrelationValues;
    Vector<Scalar> fixedEffects;

    const REMLAnalysis::Input<Scalar> input{
        denseComponents, componentIndices, reducedComponentIndices, covariates,
        phenotype, variableNames, heritabilityNames, sampleCount,
        phenotypicVariance, secondPhenotypicVariance, options.priorProportions,
        options.priorVariances, true, false, ignoreResidualCovariance,
        options.noCorrelationConstraint, options.maxIterations,
        options.fixedVariance, options.forceConverge, options.noConverge,
        options.allowConstrainedRun, options.inversion, inverseV, projection,
        method, informationNotInvertible, vInverseMethod, components,
        originalComponents, bivariatePositions, previousPositions,
        fixedCorrelationValues, options.predictRandomEffects,
        options.estimateFixedEffects, options.estimateFixedEffectVariance,
        options.noConstraint, true, false, options.crossValidation, fixedEffects,
        REMLReport::CaseControl{caseControl1, caseProportion1, prevalence1},
        REMLReport::CaseControl{caseControl2, caseProportion2, prevalence2},
        state.samples.familyIds, state.samples.individualIds, state.samples.keep,
        options.outputPrefix};
    REMLAnalysis::run(input);
}

} // namespace

void BivariateREMLWorkflow::run(const Options& options) {
#ifdef SINGLE_PRECISION
    runImpl<float>(options);
#else
    runImpl<double>(options);
#endif
}
