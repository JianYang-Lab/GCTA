#include "analysis/grm/GRMMerge.h"

#include "analysis/grm/DenseGRM.h"

#include "individual/IdMap.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <fstream>
#include <istream>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

std::vector<std::string> GRMMerge::readFileNames(std::istream& input) {
    std::vector<std::string> names;
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty()) continue;

        std::vector<std::string> fields;
        splitFields(line, fields);
        if (fields.size() == 1) names.push_back(fields[0]);
    }
    return names;
}

std::vector<std::string> GRMMerge::readFileList(const std::string& grmListFile, bool outLog) {
    std::ifstream listFile(grmListFile.c_str());
    if (!listFile) LOGGER.e(0, "cannot open the file [" + grmListFile + "] to read.");
    std::vector<std::string> grmFiles = readFileNames(listFile);
    if (outLog) LOGGER << "There are " << grmFiles.size() << " GRM file names specified in [" + grmListFile + "]." << std::endl;
    if (grmFiles.size() > 1000) {
        LOGGER.e(0, "too many GRM file names specified in [" + grmListFile + "]. The maximum number is 1000.");
    }
    if (grmFiles.size() < 1) LOGGER.e(0, "no GRM file name is found in [" + grmListFile + "].");
    return grmFiles;
}

GRMMerge::IdFile GRMMerge::readIds(const std::string& grmFile, bool outIdLog, Samples& samples) {
    const std::string grmIdFile = grmFile + ".grm.id";
    if (outIdLog) LOGGER << "Reading IDs of the GRM from [" + grmIdFile + "]." << std::endl;
    std::ifstream input(grmIdFile.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + grmIdFile + "] to read.");
    std::string token, id;
    IdFile ids;
    while (input) {
        input >> token;
        if (input.eof()) break;
        ids.familyIds.push_back(token);
        id = token + ":";
        input >> token;
        ids.individualIds.push_back(token);
        id += token;
        ids.ids.push_back(id);
        std::getline(input, token);
    }
    input.close();
    const int count = ids.ids.size();
    if (outIdLog) LOGGER << count << " IDs are read from [" + grmIdFile + "]." << std::endl;

    if (samples.idMap.empty()) {
        samples.familyIds = ids.familyIds;
        samples.individualIds = ids.individualIds;
        samples.keep.resize(samples.familyIds.size());
        samples.idMap.clear();
        int size = 0;
        const int numFamilyIds = static_cast<int>(samples.familyIds.size());
        for (int i = 0; i < numFamilyIds; i++) {
            samples.keep[i] = i;
            samples.idMap.insert(std::pair<std::string, int>(
                samples.familyIds[i] + ":" + samples.individualIds[i], i));
            if (size == static_cast<int>(samples.idMap.size())) {
                LOGGER.e(0, "Duplicate individual ID found: \"" + samples.familyIds[i] + "\t" +
                                samples.individualIds[i] + "\".");
            }
            size = samples.idMap.size();
        }
    }

    return ids;
}

DenseGRM::MatrixData GRMMerge::merge(const std::vector<Source>& sources,
                                     const std::vector<std::string>& commonIds) {
    const int count = commonIds.size();
    Eigen::MatrixXd weighted = Eigen::MatrixXd::Zero(count, count);
    Eigen::MatrixXd counts = Eigen::MatrixXd::Zero(count, count);
    for (const auto& source : sources) {
        std::vector<int> indices;
        lookupIndices(commonIds, source.ids, indices);
        for (int i = 0; i < count; i++) {
            for (int j = 0; j <= i; j++) {
                if (indices[i] >= indices[j]) {
                    weighted(i, j) += source.data.matrix(indices[i], indices[j]) *
                                      source.data.counts(indices[i], indices[j]);
                    counts(i, j) += source.data.counts(indices[i], indices[j]);
                } else {
                    weighted(i, j) += source.data.matrix(indices[j], indices[i]) *
                                      source.data.counts(indices[j], indices[i]);
                    counts(i, j) += source.data.counts(indices[j], indices[i]);
                }
            }
        }
    }

    DenseGRM::MatrixData merged = sources.back().data;
    for (int i = 0; i < count; i++) {
        for (int j = 0; j <= i; j++) {
            if (counts(i, j) == 0) merged.matrix(i, j) = 0;
            else merged.matrix(i, j) = weighted(i, j) / counts(i, j);
            merged.counts(i, j) = counts(i, j);
        }
    }
    LOGGER << "\n"
           << sources.size() << " GRMs have been merged together." << std::endl;
    return merged;
}

void GRMMerge::merge(const std::string& grmListFile, bool binary,
                     const std::string& outputPrefix, bool outputBinary) {
    const std::vector<std::string> grmFiles = readFileList(grmListFile, true);

    Samples samples;
    for (const std::string& grmFile : grmFiles) {
        const IdFile ids = readIds(grmFile, false, samples);
        keep_id_map(ids.ids, samples.idMap, samples.keep);
    }
    std::vector<std::string> commonIds;
    for (std::size_t i = 0; i < samples.keep.size(); i++) {
        commonIds.push_back(samples.familyIds[samples.keep[i]] + ":" +
                            samples.individualIds[samples.keep[i]]);
    }
    const int count = commonIds.size();
    if (count == 0) LOGGER.e(0, "no individual is in common among the GRM files.");
    LOGGER << count << " individuals in common in the GRM files." << std::endl;

    std::vector<Source> sources;
    sources.reserve(grmFiles.size());
    for (std::size_t fileIndex = 0; fileIndex < grmFiles.size(); fileIndex++) {
        LOGGER << "Reading the GRM from the " << fileIndex + 1 << "th file ..." << std::endl;
        const IdFile ids = readIds(grmFiles[fileIndex], true, samples);
        DenseGRM::MatrixData data = DenseGRM::read(
            grmFiles[fileIndex], static_cast<int>(ids.ids.size()), binary, false, false);
        sources.push_back({ids.ids, std::move(data)});
    }
    const DenseGRM::MatrixData merged = merge(sources, commonIds);

    const DenseGRM::Output output{merged.matrix, merged.counts,
                                  samples.familyIds, samples.individualIds, samples.keep};
    DenseGRM::write(output, outputPrefix, outputBinary);
}
