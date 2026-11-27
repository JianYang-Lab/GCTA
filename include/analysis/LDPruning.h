#ifndef LD_PRUNING_H
#define LD_PRUNING_H

#include <vector>

namespace LDPruning {
    std::vector<int> correlatedMarkers(int size, int start, const float *rsq, double cutoff);
}

#endif
