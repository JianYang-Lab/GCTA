#include "data/SnpFilter.h"

#include <algorithm>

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
}
