#ifndef LD_PRUNING_H
#define LD_PRUNING_H

#include <functional>
#include <string>
#include <vector>

namespace LDPruning {
    std::vector<int> correlatedMarkers(int size, int start, const float *rsq, double cutoff);
    void pruneBlocks(const float *genotypes, int sampleCount, int markerCount,
                     const std::vector<int> &points, const std::vector<int> &include,
                     const std::vector<int> &chromosomes, double cutoff,
                     std::vector<int> &removed);
    void runLegacy(const float *genotypes, int sampleCount, int markerCount,
                   const std::vector<int> &primaryPoints,
                   const std::vector<int> &secondaryPoints,
                   const std::vector<int> &include,
                   const std::vector<int> &chromosomes, double cutoff,
                   const std::vector<std::string> &markerNames,
                   std::vector<int> &retained,
                   const std::string &outputPrefix,
                   const std::function<void(const std::vector<std::string> &)> &removeCallback);
}

#endif
