#include "analysis/GRMMerge.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <istream>
#include <map>
#include <string>
#include <vector>

namespace {

std::vector<int> matchIds(const std::vector<std::string> &common,
                          const std::vector<std::string> &source) {
    std::map<std::string, int> positions;
    for(int i = 0; i < static_cast<int>(source.size()); i++) positions.insert({source[i], i});

    std::vector<int> matches;
    matches.reserve(common.size());
    for(const auto &id : common) {
        const auto found = positions.find(id);
        matches.push_back(found == positions.end() ? -9 : found->second);
    }
    return matches;
}

}

std::vector<std::string> GRMMerge::readFileNames(std::istream &input) {
    std::vector<std::string> names;
    std::string line;
    while(std::getline(input, line)) {
        if(line.empty()) continue;

        std::vector<std::string> fields;
        split_legacy_string(line, fields);
        if(fields.size() == 1) names.push_back(fields[0]);
    }
    return names;
}

DenseGRM::MatrixData GRMMerge::merge(const std::vector<Source> &sources,
                                     const std::vector<std::string> &commonIds) {
    const int count = commonIds.size();
    Eigen::MatrixXd weighted = Eigen::MatrixXd::Zero(count, count);
    Eigen::MatrixXd counts = Eigen::MatrixXd::Zero(count, count);
    for(const auto &source : sources) {
        const std::vector<int> indices = matchIds(commonIds, source.ids);
        for(int i = 0; i < count; i++) {
            for(int j = 0; j <= i; j++) {
                if(indices[i] >= indices[j]) {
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
    for(int i = 0; i < count; i++) {
        for(int j = 0; j <= i; j++) {
            if(counts(i, j) == 0) merged.matrix(i, j) = 0;
            else merged.matrix(i, j) = weighted(i, j) / counts(i, j);
            merged.counts(i, j) = counts(i, j);
        }
    }
    LOGGER << "\n" << sources.size() << " GRMs have been merged together." << std::endl;
    return merged;
}
