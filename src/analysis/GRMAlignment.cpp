#include "analysis/GRMAlignment.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <string>
#include <vector>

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
