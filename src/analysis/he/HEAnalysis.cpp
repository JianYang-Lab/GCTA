#include "analysis/he/HEAnalysis.h"

#include "analysis/grm/GRMMerge.h"
#include "analysis/he/HEBivariate.h"
#include "analysis/he/HERegression.h"
#include "analysis/reml/REMLInput.h"
#include "analysis/reml/REMLSampleLayout.h"

#include "individual/IdMap.h"
#include "individual/formats/IdList.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <cstddef>
#include <fstream>
#include <map>
#include <optional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

struct GrmFiles {
    std::vector<std::string> ids;
    int individuals = 0;
    std::vector<std::ifstream*> streams;
};

// Mirrors the legacy GRM staging: IDs come from every component in list order,
// sample maps are initialized from the first component, and only the last
// component's ID list narrows the keep set.
GrmFiles openGrmFiles(const HEAnalysis::Options& options, GRMMerge::Samples& samples) {
    std::vector<std::string> prefixes;
    if (options.multiGrm) prefixes = GRMMerge::readFileList(options.grmFile, false);
    else prefixes.push_back(options.grmFile);

    GrmFiles files;
    HERegression::GrmInputs inputs = HERegression::openGrmInputs(
        prefixes, files.ids,
        [&samples](const std::string& prefix, std::vector<std::string>& ids) {
            GRMMerge::IdFile current = GRMMerge::readIds(prefix, true, samples);
            ids = std::move(current.ids);
            return static_cast<int>(ids.size());
        });
    files.individuals = inputs.individuals;
    files.streams = std::move(inputs.streams);
    return files;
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

std::vector<std::string> readIndividualIds(const std::string& filename) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    std::vector<std::string> ids = IdList::readIndividualList(input);
    input.close();
    return ids;
}

void filterSamples(const HEAnalysis::Options& options, GRMMerge::Samples& samples) {
    if (!options.keepFile.empty()) {
        const std::vector<std::string> ids = readIndividualIds(options.keepFile);
        keep_id_map(ids, samples.idMap, samples.keep);
        LOGGER << samples.keep.size() << " individuals are kept from ["
               << options.keepFile << "]." << std::endl;
    }
    if (!options.removeFile.empty()) {
        const std::vector<std::string> ids = readIndividualIds(options.removeFile);
        const std::size_t previous = samples.keep.size();
        remove_id_map(ids, samples.idMap, samples.keep);
        LOGGER << previous - samples.keep.size() << " individuals are removed from ["
               << options.removeFile << "] and there are " << samples.keep.size()
               << " individuals remaining." << std::endl;
    }
}

void requireSamples(const GRMMerge::Samples& samples) {
    const std::size_t count = samples.keep.size();
    if (count < 1) LOGGER.e(0, "no individual is in common among the input files.");
    LOGGER << count << " individuals are in common in these files." << std::endl;
}

std::vector<HERegression::Reader> makeReaders(
    const std::vector<std::ifstream*>& streams) {
    std::vector<HERegression::Reader> readers;
    for (std::ifstream* stream : streams) {
        readers.emplace_back([stream, read_value = 0.0f]() mutable {
            stream->read(reinterpret_cast<char*>(&read_value), sizeof(float));
            return read_value;
        });
    }
    return readers;
}

template <typename Scalar>
void runUnivariateImpl(const HEAnalysis::Options& options) {
    GRMMerge::Samples samples;
    const GrmFiles grm = openGrmFiles(options, samples);
    keep_id_map(grm.ids, samples.idMap, samples.keep);

    const REMLInput::Phenotypes phenotypes = REMLInput::readPhenotypes(
        options.phenotypeFile, options.selectedTrait);
    adoptPhenotypes(samples, phenotypes);
    keep_id_map(phenotypes.rows.ids, samples.idMap, samples.keep);

    filterSamples(options, samples);
    requireSamples(samples);

    REMLSampleLayout::Layout<Scalar> layout = REMLSampleLayout::alignPhenotype<Scalar>(
        samples.familyIds, samples.individualIds, samples.keep,
        phenotypes.rows.ids, phenotypes.rows.values, options.selectedTrait);
    std::vector<std::string> commonIds = std::move(layout.ids);
    HERegression::Vector<Scalar> phenotype = std::move(layout.phenotype);

    std::vector<int> grmKeep;
    lookupIndices(commonIds, grm.ids, grmKeep);

    const std::vector<HERegression::Reader> readers = makeReaders(grm.streams);
    const HERegression::Finalize closeInputs = [&grm]() {
        for (std::ifstream* stream : grm.streams) stream->close();
    };
    const HERegression::Input<Scalar> input{
        phenotype, grmKeep, grm.individuals, readers, closeInputs, options.outputPrefix};
    HERegression::run(input);
}

template <typename Scalar>
void runBivariateImpl(const HEAnalysis::Options& options) {
    GRMMerge::Samples samples;
    const GrmFiles grm = openGrmFiles(options, samples);
    keep_id_map(grm.ids, samples.idMap, samples.keep);

    const REMLInput::Phenotypes phenotypes = REMLInput::readPhenotypes(
        options.phenotypeFile, options.selectedTrait,
        std::optional<int>(options.secondTrait));
    adoptPhenotypes(samples, phenotypes);
    keep_id_map(phenotypes.rows.ids, samples.idMap, samples.keep);

    filterSamples(options, samples);
    requireSamples(samples);

    std::vector<std::string> commonIds;
    commonIds.reserve(samples.keep.size());
    for (std::size_t i = 0; i < samples.keep.size(); i++) {
        const int row = samples.keep[i];
        commonIds.push_back(samples.familyIds[row] + ":" + samples.individualIds[row]);
    }

    HEBivariate::Layout<Scalar> layout = HEBivariate::alignPhenotypes<Scalar>(
        commonIds, phenotypes.rows.ids, phenotypes.rows.values,
        options.selectedTrait, options.secondTrait, grm.ids);

    const std::vector<HERegression::Reader> readers = makeReaders(grm.streams);
    const HERegression::Finalize closeInputs = [&grm]() {
        for (std::ifstream* stream : grm.streams) stream->close();
    };
    const HEBivariate::Input<Scalar> input{
        layout.firstPhenotype, layout.secondPhenotype, layout.firstGrmKeep,
        layout.secondGrmKeep, grm.individuals, readers, closeInputs,
        options.outputPrefix};
    HEBivariate::run(input);
}

} // namespace

void HEAnalysis::runUnivariate(const Options& options) {
#ifdef SINGLE_PRECISION
    runUnivariateImpl<float>(options);
#else
    runUnivariateImpl<double>(options);
#endif
}

void HEAnalysis::runBivariate(const Options& options) {
#ifdef SINGLE_PRECISION
    runBivariateImpl<float>(options);
#else
    runBivariateImpl<double>(options);
#endif
}
