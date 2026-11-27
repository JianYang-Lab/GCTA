#include "analysis/LDPruning.h"

#include <algorithm>
#include <map>
#include <vector>

std::vector<int> LDPruning::correlatedMarkers(int size, int start, const float *rsq, double cutoff) {
    int buffer = 0;
    std::vector<int> first;
    std::vector<int> second;
    for(int i = 0; i < size; i++) {
        for(int j = 0; j < i; j++) {
            if(rsq[i * size + j] > cutoff) {
                first.push_back(i + start);
                second.push_back(j + start);
            }
        }
    }

    std::vector<int> uniqueIds(first);
    uniqueIds.insert(uniqueIds.end(), second.begin(), second.end());
    std::stable_sort(uniqueIds.begin(), uniqueIds.end());
    uniqueIds.erase(std::unique(uniqueIds.begin(), uniqueIds.end()), uniqueIds.end());
    std::map<int, int> counts;
    for(int i = 0; i < static_cast<int>(uniqueIds.size()); i++) {
        buffer = std::count(first.begin(), first.end(), uniqueIds[i]) +
            std::count(second.begin(), second.end(), uniqueIds[i]);
        counts.insert({uniqueIds[i], buffer});
    }

    #pragma omp parallel for
    for(int i = 0; i < static_cast<int>(first.size()); i++) {
        const auto firstCount = counts.find(first[i]);
        const auto secondCount = counts.find(second[i]);
        if(firstCount->second < secondCount->second) {
            buffer = first[i];
            first[i] = second[i];
            second[i] = buffer;
        }
    }
    std::stable_sort(first.begin(), first.end());
    first.erase(std::unique(first.begin(), first.end()), first.end());
    return first;
}
