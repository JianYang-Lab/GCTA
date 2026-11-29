#include "analysis/GRMAlignment.h"

#include "analysis/GRMMerge.h"

#include "data/io/DenseGRM.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <fstream>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace {

struct IdFile {
    std::vector<std::string> familyIds;
    std::vector<std::string> individualIds;
    std::vector<std::string> ids;
};

struct Samples {
    std::vector<std::string> familyIds;
    std::vector<std::string> individualIds;
    std::vector<int> keep;
    std::map<std::string, int> idMap;
};

IdFile readIds(const std::string &grmFile, bool outIdLog, Samples &samples) {
    const std::string grmIdFile = grmFile + ".grm.id";
    if(outIdLog) LOGGER << "Reading IDs of the GRM from [" + grmIdFile + "]." << std::endl;
    std::ifstream input(grmIdFile.c_str());
    if(!input) LOGGER.e(0, "cannot open the file [" + grmIdFile + "] to read.");
    std::string token, id;
    IdFile ids;
    while(input) {
        input >> token;
        if(input.eof()) break;
        ids.familyIds.push_back(token);
        id = token + ":";
        input >> token;
        ids.individualIds.push_back(token);
        id += token;
        ids.ids.push_back(id);
        getline(input, token);
    }
    input.close();
    const int count = ids.ids.size();
    if(outIdLog) LOGGER << count << " IDs are read from [" + grmIdFile + "]." << std::endl;

    if(samples.idMap.empty()) {
        samples.familyIds = ids.familyIds;
        samples.individualIds = ids.individualIds;
        samples.keep.resize(samples.familyIds.size());
        samples.idMap.clear();
        int size = 0;
        for(int i = 0; i < static_cast<int>(samples.familyIds.size()); i++) {
            samples.keep[i] = i;
            samples.idMap.insert(std::pair<std::string, int>(
                samples.familyIds[i] + ":" + samples.individualIds[i], i));
            if(size == static_cast<int>(samples.idMap.size())) {
                LOGGER.e(0, "Duplicate individual ID found: \"" + samples.familyIds[i] + "\t" +
                    samples.individualIds[i] + "\".");
            }
            size = samples.idMap.size();
        }
    }

    return ids;
}

}

template<typename Scalar>
GRMAlignment::Matrix<Scalar> GRMAlignment::copyMatrix(const Matrix<Scalar> &source, const std::vector<int> &kp)
{
    const unsigned long n = kp.size();
    unsigned long i = 0, j = 0;
    Matrix<Scalar> result(n, n);
    #pragma omp parallel for private(j)
    for(i = 0; i < n; i++) {
        for(j = 0; j <= i; j++) {
            result(j, i) = result(i, j) = source(kp[i], kp[j]);
        }
    }
    return result;
}

template<typename Scalar>
GRMAlignment::Matrix<Scalar> GRMAlignment::alignMatrix(const Matrix<Scalar> &source, const std::vector<int> &kp)
{
    const unsigned long n = kp.size();
    unsigned long j = 0, k = 0;
    Matrix<Scalar> result(n, n);
    #pragma omp parallel for private(k)
    for(j = 0; j < n; j++) {
        for(k = 0; k <= j; k++) {
            if(kp[j] >= kp[k]) result(k, j) = result(j, k) = source(kp[j], kp[k]);
            else result(k, j) = result(j, k) = source(kp[k], kp[j]);
        }
    }
    return result;
}

void GRMAlignment::align(const std::string &grmListFile, bool binary) {
    std::ifstream listFile(grmListFile.c_str());
    if(!listFile) LOGGER.e(0, "cannot open the file [" + grmListFile + "] to read.");
    std::vector<std::string> grmFiles = GRMMerge::readFileNames(listFile);
    LOGGER << "There are " << grmFiles.size() << " GRM file names specified in [" + grmListFile + "]." << std::endl;
    if(grmFiles.size() > 1000) {
        LOGGER.e(0, "too many GRM file names specified in [" + grmListFile + "]. The maximum number is 1000.");
    }
    if(grmFiles.size() < 1) LOGGER.e(0, "no GRM file name is found in [" + grmListFile + "].");

    Samples samples;
    for(int f = 0; f < static_cast<int>(grmFiles.size()); f++) {
        const IdFile ids = readIds(grmFiles[f], false, samples);
        keep_id_map(ids.ids, samples.idMap, samples.keep);
    }
    if(samples.keep.empty()) LOGGER.e(0, "no individual is in common among the GRM files.");
    LOGGER << samples.keep.size() << " individuals are in common among the GRM files." << std::endl;

    std::vector<Source> sources;
    sources.reserve(grmFiles.size());
    for(int f = 0; f < static_cast<int>(grmFiles.size()); f++) {
        LOGGER << "Reading the GRM from the " << f + 1 << "th file ..." << std::endl;
        const IdFile ids = readIds(grmFiles[f], true, samples);
        DenseGRM::MatrixData data = DenseGRM::read(
            grmFiles[f], static_cast<int>(ids.ids.size()), binary, false, false);
        sources.push_back({grmFiles[f], ids.ids, std::move(data)});
    }
    GRMAlignment::write(sources, samples.familyIds, samples.individualIds, samples.keep);
}

std::vector<DenseGRM::MatrixData> GRMAlignment::write(
    const std::vector<Source> &sources,
    const std::vector<std::string> &familyIds,
    const std::vector<std::string> &individualIds,
    const std::vector<int> &keep) {
    std::vector<std::string> commonIds;
    std::vector<std::string> commonFamilyIds;
    std::vector<std::string> commonIndividualIds;
    std::vector<int> outputKeep(keep.size());
    for(int i = 0; i < static_cast<int>(keep.size()); i++) {
        commonIds.push_back(familyIds[keep[i]] + ":" + individualIds[keep[i]]);
        commonFamilyIds.push_back(familyIds[keep[i]]);
        commonIndividualIds.push_back(individualIds[keep[i]]);
        outputKeep[i] = i;
    }

    std::vector<DenseGRM::MatrixData> aligned;
    aligned.reserve(sources.size());
    for(const auto &source : sources) {
        std::vector<int> indices;
        match_legacy_ids(commonIds, source.ids, indices);
        const int count = commonIds.size();
        DenseGRM::MatrixData current;
        current.matrix = Eigen::MatrixXd::Zero(count, count);
        current.counts = Eigen::MatrixXf::Zero(count, count);
        for(int i = 0; i < count; i++) {
            for(int j = 0; j <= i; j++) {
                if(indices[i] >= indices[j]) {
                    current.matrix(i, j) = source.data.matrix(indices[i], indices[j]) *
                        source.data.counts(indices[i], indices[j]);
                    current.counts(i, j) = source.data.counts(indices[i], indices[j]);
                } else {
                    current.matrix(i, j) = source.data.matrix(indices[j], indices[i]) *
                        source.data.counts(indices[j], indices[i]);
                    current.counts(i, j) = source.data.counts(indices[j], indices[i]);
                }
            }
        }
        for(int i = 0; i < count; i++) {
            for(int j = 0; j <= i; j++) {
                if(current.counts(i, j) == 0) current.matrix(i, j) = 0;
                else current.matrix(i, j) = current.matrix(i, j) / current.counts(i, j);
                current.counts(i, j) = current.counts(i, j);
            }
        }

        DenseGRM::Output output{current.matrix, current.counts,
            commonFamilyIds, commonIndividualIds, outputKeep};
        DenseGRM::write(output, source.prefix + ".aligned", true);
        aligned.push_back(std::move(current));
    }
    LOGGER << "\n" << sources.size() << " GRMs have been aligned." << std::endl;
    return aligned;
}

template GRMAlignment::Matrix<float> GRMAlignment::copyMatrix<float>(const Matrix<float> &, const std::vector<int> &);
template GRMAlignment::Matrix<double> GRMAlignment::copyMatrix<double>(const Matrix<double> &, const std::vector<int> &);
template GRMAlignment::Matrix<float> GRMAlignment::alignMatrix<float>(const Matrix<float> &, const std::vector<int> &);
template GRMAlignment::Matrix<double> GRMAlignment::alignMatrix<double>(const Matrix<double> &, const std::vector<int> &);
