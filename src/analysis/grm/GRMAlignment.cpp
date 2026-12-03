#include "analysis/grm/GRMAlignment.h"

#include "analysis/grm/GRMMerge.h"

#include "analysis/grm/DenseGRM.h"

#include "individual/IdMap.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <ostream>
#include <string>
#include <utility>
#include <vector>

template <typename Scalar>
GRMAlignment::Matrix<Scalar> GRMAlignment::copyMatrix(const Matrix<Scalar>& source, const std::vector<int>& kp) {
    const unsigned long numIndi = kp.size();
    unsigned long i = 0, j = 0;
    Matrix<Scalar> result(numIndi, numIndi);
    #pragma omp parallel for private(j)
    for (i = 0; i < numIndi; i++) {
        for (j = 0; j <= i; j++) {
            result(j, i) = result(i, j) = source(kp[i], kp[j]);
        }
    }
    return result;
}

template <typename Scalar>
GRMAlignment::Matrix<Scalar> GRMAlignment::alignMatrix(const Matrix<Scalar>& source, const std::vector<int>& kp) {
    const unsigned long numIndi = kp.size();
    unsigned long j = 0, k = 0;
    Matrix<Scalar> result(numIndi, numIndi);
    #pragma omp parallel for private(k)
    for (j = 0; j < numIndi; j++) {
        for (k = 0; k <= j; k++) {
            if (kp[j] >= kp[k]) result(k, j) = result(j, k) = source(kp[j], kp[k]);
            else result(k, j) = result(j, k) = source(kp[k], kp[j]);
        }
    }
    return result;
}

void GRMAlignment::align(const std::string& grmListFile, bool binary) {
    const std::vector<std::string> grmFiles = GRMMerge::readFileList(grmListFile, true);

    GRMMerge::Samples samples;
    for (const std::string& grmFile : grmFiles) {
        const GRMMerge::IdFile ids = GRMMerge::readIds(grmFile, false, samples);
        keep_id_map(ids.ids, samples.idMap, samples.keep);
    }
    if (samples.keep.empty()) LOGGER.e(0, "no individual is in common among the GRM files.");
    LOGGER << samples.keep.size() << " individuals are in common among the GRM files." << std::endl;

    std::vector<Source> sources;
    sources.reserve(grmFiles.size());
    for (std::size_t fileIndex = 0; fileIndex < grmFiles.size(); fileIndex++) {
        LOGGER << "Reading the GRM from the " << fileIndex + 1 << "th file ..." << std::endl;
        const GRMMerge::IdFile ids = GRMMerge::readIds(grmFiles[fileIndex], true, samples);
        DenseGRM::MatrixData data = DenseGRM::read(
            grmFiles[fileIndex], static_cast<int>(ids.ids.size()), binary, false, false);
        sources.push_back({grmFiles[fileIndex], ids.ids, std::move(data)});
    }
    GRMAlignment::write(sources, samples.familyIds, samples.individualIds, samples.keep);
}

std::vector<DenseGRM::MatrixData> GRMAlignment::write(
    const std::vector<Source>& sources,
    const std::vector<std::string>& familyIds,
    const std::vector<std::string>& individualIds,
    const std::vector<int>& keep) {
    std::vector<std::string> commonIds;
    std::vector<std::string> commonFamilyIds;
    std::vector<std::string> commonIndividualIds;
    std::vector<int> outputKeep(keep.size());
    const int numKept = static_cast<int>(keep.size());
    for (int i = 0; i < numKept; i++) {
        commonIds.push_back(familyIds[keep[i]] + ":" + individualIds[keep[i]]);
        commonFamilyIds.push_back(familyIds[keep[i]]);
        commonIndividualIds.push_back(individualIds[keep[i]]);
        outputKeep[i] = i;
    }

    std::vector<DenseGRM::MatrixData> aligned;
    aligned.reserve(sources.size());
    for (const auto& source : sources) {
        std::vector<int> indices;
        lookupIndices(commonIds, source.ids, indices);
        const int count = commonIds.size();
        DenseGRM::MatrixData current;
        current.matrix = Eigen::MatrixXd::Zero(count, count);
        current.counts = Eigen::MatrixXf::Zero(count, count);
        for (int i = 0; i < count; i++) {
            for (int j = 0; j <= i; j++) {
                if (indices[i] >= indices[j]) {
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
        for (int i = 0; i < count; i++) {
            for (int j = 0; j <= i; j++) {
                if (current.counts(i, j) == 0) current.matrix(i, j) = 0;
                else current.matrix(i, j) = current.matrix(i, j) / current.counts(i, j);
                current.counts(i, j) = current.counts(i, j);
            }
        }

        DenseGRM::Output output{current.matrix, current.counts,
                                commonFamilyIds, commonIndividualIds, outputKeep};
        DenseGRM::write(output, source.prefix + ".aligned", true);
        aligned.push_back(std::move(current));
    }
    LOGGER << "\n"
           << sources.size() << " GRMs have been aligned." << std::endl;
    return aligned;
}

template GRMAlignment::Matrix<float> GRMAlignment::copyMatrix<float>(const Matrix<float>&, const std::vector<int>&);
template GRMAlignment::Matrix<double> GRMAlignment::copyMatrix<double>(const Matrix<double>&, const std::vector<int>&);
template GRMAlignment::Matrix<float> GRMAlignment::alignMatrix<float>(const Matrix<float>&, const std::vector<int>&);
template GRMAlignment::Matrix<double> GRMAlignment::alignMatrix<double>(const Matrix<double>&, const std::vector<int>&);
