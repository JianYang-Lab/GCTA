#include "data/SnpFilter.h"

#include <algorithm>
#include <cstdlib>

namespace SnpFilter {
    Result filterMafMin(const std::map<std::string, int> &snpNameMap,
                        const std::vector<double> &mu, double maf) {
        Result result;
        for (const auto &item : snpNameMap) {
            const double fbuf = mu[item.second] * 0.5;
            if (fbuf <= maf || (1.0 - fbuf) <= maf) continue;
            result.snpNameMap.insert(item);
            result.include.push_back(item.second);
        }
        std::stable_sort(result.include.begin(), result.include.end());
        return result;
    }

    Result filterMafMax(const std::map<std::string, int> &snpNameMap,
                        const std::vector<double> &mu, double maxMaf) {
        Result result;
        for (const auto &item : snpNameMap) {
            const double fbuf = mu[item.second] * 0.5;
            if (fbuf > maxMaf && 1.0 - fbuf > maxMaf) continue;
            result.snpNameMap.insert(item);
            result.include.push_back(item.second);
        }
        std::stable_sort(result.include.begin(), result.include.end());
        return result;
    }

    std::vector<std::string> namesInRegion(
        const std::vector<int> &include, const std::vector<int> &chr,
        const std::vector<int> &bp, const std::vector<std::string> &snpName,
        int chrTarget, int bpTarget, int windSize) {
        std::vector<std::string> names;
        for (const int index : include) {
            if (chr[index] == chrTarget && std::abs(bp[index] - bpTarget) <= windSize) {
                names.push_back(snpName[index]);
            }
        }
        return names;
    }

    Result filterChrRange(const std::map<std::string, int> &snpNameMap,
                          const std::vector<int> &chr, int chrStart, int chrEnd) {
        Result result;
        for (const auto &item : snpNameMap) {
            if (chr[item.second] >= chrStart && chr[item.second] <= chrEnd) {
                result.snpNameMap.insert(item);
                result.include.push_back(item.second);
            }
        }
        std::stable_sort(result.include.begin(), result.include.end());
        return result;
    }

    std::vector<std::string> filterTargetList(
        const std::map<std::string, int> &allSnpNameMap,
        std::map<std::string, int> &snpNameMap,
        const std::vector<std::string> &requested) {
        std::vector<std::string> retained = requested;
        for (int i = static_cast<int>(retained.size()) - 1; i >= 0; i--) {
            const auto iter = allSnpNameMap.find(retained[i]);
            if (iter != allSnpNameMap.end()) snpNameMap.insert(*iter);
            else retained.erase(retained.begin() + i);
        }
        return retained;
    }
}
