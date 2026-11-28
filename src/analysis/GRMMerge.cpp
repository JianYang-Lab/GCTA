#include "analysis/GRMMerge.h"

#include "infra/Logger.h"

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
        bool look = false;
        std::string strBuf;
        // Mirrors legacy StrFunc::split_string with its default separators.
        std::string symbolPool = "`1234567890-=~!@#$%^&*()_+qwertyuiop[]\\asdfghjkl;'zxcvbnm,./QWERTYUIOP{}|ASDFGHJKL:\"ZXCVBNM<>? \t\n";
        const std::string separator = " ,\t;\n";
        for(char separatorChar : separator) {
            const std::string::size_type pos = symbolPool.find(separatorChar);
            if(pos != std::string::npos) symbolPool.erase(symbolPool.begin() + pos);
        }

        for(char c : line) {
            if(symbolPool.find(c) != std::string::npos) {
                if(!look) look = true;
                strBuf += c;
            } else if(look) {
                look = false;
                fields.push_back(strBuf);
                strBuf.clear();
            }
        }
        if(look) fields.push_back(strBuf);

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
