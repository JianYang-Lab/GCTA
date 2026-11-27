#ifndef LD_PRUNING_H
#define LD_PRUNING_H

#include <vector>

namespace LDPruning {
    std::vector<int> correlatedMarkers(int size, int start, const float *rsq, double cutoff);
    void pruneBlocks(const float *genotypes, int sampleCount, int markerCount,
                     const std::vector<int> &points, const std::vector<int> &include,
                     const std::vector<int> &chromosomes, double cutoff,
                     std::vector<int> &removed);
}

#endif
