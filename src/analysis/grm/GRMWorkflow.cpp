#include "analysis/grm/GRMWorkflow.h"

#include "analysis/grm/DenseGRM.h"
#include "analysis/grm/GRMManipulation.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/grm/GRMPruning.h"
#include "analysis/pca/PCA.h"

#include "individual/IdMap.h"
#include "individual/formats/AnnotationFile.h"
#include "individual/formats/IdList.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <Eigen/Dense>

#include <fstream>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

struct State {
    GRMMerge::Samples samples;
    std::vector<int> sex;
    Eigen::MatrixXd matrix;
    Eigen::MatrixXf counts;
};

// The legacy reader initialized sex only when it also initialized the IDs.
GRMMerge::IdFile readIds(const std::string& grmFile, bool outIdLog, State& state) {
    const bool initialize = state.samples.idMap.empty();
    GRMMerge::IdFile ids = GRMMerge::readIds(grmFile, outIdLog, state.samples);
    if (initialize) state.sex.resize(state.samples.familyIds.size());
    return ids;
}

void readGrmFile(const GRMWorkflow::Options& options, const std::string& grmFile,
                 bool outIdLog, bool dontReadCounts, State& state) {
    const GRMMerge::IdFile ids = readIds(grmFile, outIdLog, state);

    DenseGRM::MatrixData data = DenseGRM::read(
        grmFile, static_cast<int>(ids.ids.size()), options.inputBinary, dontReadCounts, false);
    state.matrix = std::move(data.matrix);
    if (!dontReadCounts) state.counts = std::move(data.counts);
}

void mergeGrms(const GRMWorkflow::Options& options, State& state) {
    const std::vector<std::string> grmFiles = GRMMerge::readFileList(options.grmFile, true);

    for (const std::string& grmFile : grmFiles) {
        const GRMMerge::IdFile ids = readIds(grmFile, false, state);
        keep_id_map(ids.ids, state.samples.idMap, state.samples.keep);
    }
    std::vector<std::string> commonIds;
    for (int i = 0; i < static_cast<int>(state.samples.keep.size()); i++) {
        commonIds.push_back(state.samples.familyIds[state.samples.keep[i]] + ":" +
                            state.samples.individualIds[state.samples.keep[i]]);
    }
    const auto count = static_cast<int>(commonIds.size());
    if (count == 0) LOGGER.e(0, "no individual is in common among the GRM files.");
    else LOGGER << count << " individuals in common in the GRM files." << std::endl;

    std::vector<GRMMerge::Source> sources;
    sources.reserve(grmFiles.size());
    for (int fileIndex = 0; fileIndex < static_cast<int>(grmFiles.size()); fileIndex++) {
        LOGGER << "Reading the GRM from the " << fileIndex + 1 << "th file ..." << std::endl;
        const GRMMerge::IdFile ids = readIds(grmFiles[fileIndex], true, state);
        DenseGRM::MatrixData data = DenseGRM::read(
            grmFiles[fileIndex], static_cast<int>(ids.ids.size()), options.inputBinary, false, false);
        sources.push_back({ids.ids, std::move(data)});
    }

    DenseGRM::MatrixData merged = GRMMerge::merge(sources, commonIds);
    state.matrix = std::move(merged.matrix);
    state.counts = std::move(merged.counts);
}

std::vector<std::string> readIndividualList(const std::string& filename) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    std::vector<std::string> ids = IdList::readIndividualList(input);
    input.close();
    return ids;
}

void keepIndividuals(const std::string& filename, State& state) {
    const std::vector<std::string> ids = readIndividualList(filename);
    keep_id_map(ids, state.samples.idMap, state.samples.keep);
    LOGGER << state.samples.keep.size() << " individuals are kept from [" + filename + "]." << std::endl;
}

void removeIndividuals(const std::string& filename, State& state) {
    const std::vector<std::string> ids = readIndividualList(filename);
    const auto previous = static_cast<int>(state.samples.keep.size());
    remove_id_map(ids, state.samples.idMap, state.samples.keep);
    LOGGER << previous - static_cast<int>(state.samples.keep.size())
           << " individuals are removed from [" + filename + "] and there are "
           << state.samples.keep.size() << " individuals remaining." << std::endl;
}

void pruneCorrelatedSamples(double cutoff, State& state) {
    LOGGER << "Pruning the GRM with a cutoff of " << cutoff << " ..." << std::endl;
    const std::vector<std::string> removed = GRMManipulation::correlatedSamples(
        state.matrix, state.samples.keep, state.samples.familyIds,
        state.samples.individualIds, cutoff);
    remove_id_map(removed, state.samples.idMap, state.samples.keep);
    LOGGER << "After pruning the GRM, there are " << state.samples.keep.size()
           << " individuals (" << removed.size() << " individuals removed)." << std::endl;
}

void updateSex(const std::string& filename, State& state) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    LOGGER << "Reading sex information from [" + filename + "]." << std::endl;
    const int updated = AnnotationFile::readSexCodes(
        input, state.samples.idMap, state.samples.keep,
        static_cast<int>(state.samples.familyIds.size()), state.sex, filename);
    input.close();
    LOGGER << "Sex information for " << updated
           << " individuals are update from [" + filename + "]." << std::endl;
}

void adjustGrm(double factor, State& state) {
    LOGGER << "Adjusting the GRM for sampling errors ..." << std::endl;
    GRMManipulation::adjust(state.matrix, state.counts, state.samples.keep, factor);
}

void dosageCompensate(int mode, State& state) {
    LOGGER << "Parameterizing the GRM under the assumption of ";
    if (mode == 1) LOGGER << "full dosage compensation ..." << std::endl;
    else if (mode == 0) LOGGER << "no dosage compensation ..." << std::endl;
    GRMManipulation::dosageCompensate(state.matrix, state.samples.keep, state.sex, mode);
}

void manipulate(const GRMWorkflow::Options& options, bool dontReadCounts, State& state) {
    if (options.multiGrm) mergeGrms(options, state);
    else readGrmFile(options, options.grmFile, true, dontReadCounts, state);

    if (!options.keepFile.empty()) keepIndividuals(options.keepFile, state);
    if (!options.removeFile.empty()) removeIndividuals(options.removeFile, state);
    if (options.cutoff > -1.0) pruneCorrelatedSamples(options.cutoff, state);
    if (!options.sexFile.empty()) updateSex(options.sexFile, state);
    if (options.adjustmentFactor > -1.0) adjustGrm(options.adjustmentFactor, state);
    if (options.dosageCompensation > -1) dosageCompensate(options.dosageCompensation, state);
    if (options.cutoff > -1.0 || !options.keepFile.empty() || !options.removeFile.empty()) {
        GRMManipulation::subset(state.matrix, state.samples.keep);
        if (!dontReadCounts) GRMManipulation::subset(state.counts, state.samples.keep);
    }
}

void writeGrm(const GRMWorkflow::Options& options, const State& state) {
    const DenseGRM::Output output{state.matrix, state.counts, state.samples.familyIds,
                                  state.samples.individualIds, state.samples.keep};
    DenseGRM::write(output, options.outputPrefix, options.outputBinary);
}

void pruneBigK(const GRMWorkflow::Options& options, State& state) {
    readGrmFile(options, options.grmFile, true, false, state);
    if (!options.keepFile.empty()) keepIndividuals(options.keepFile, state);
    if (!options.removeFile.empty()) removeIndividuals(options.removeFile, state);
    GRMPruning::apply(state.matrix, state.counts, state.samples.keep, options.bigKThreshold,
                      !options.keepFile.empty() || !options.removeFile.empty());
    writeGrm(options, state);
}

void runPca(const GRMWorkflow::Options& options, State& state) {
    manipulate(options, true, state);
    state.counts.resize(0, 0);
    PCA::write(state.matrix, state.samples.familyIds, state.samples.individualIds,
               state.samples.keep, options.outputPrefix, options.pcCount);
}

} // namespace

void GRMWorkflow::run(const Options& options) {
    State state;
    switch (options.operation) {
    case Operation::Write:
        manipulate(options, false, state);
        writeGrm(options, state);
        break;
    case Operation::PruneBigK:
        pruneBigK(options, state);
        break;
    case Operation::PCA:
        runPca(options, state);
        break;
    }
}
