#include "analysis/mlma/MLMALOCO.h"

#include <cstddef>
#include <vector>

mlma_loco::State mlma_loco::build(const std::vector<int>& chromosomes, const Build& build_one) {
    State state;
    state.reserve(chromosomes.size());
    for (int chromosome : chromosomes) {
        state.push_back(Chromosome{chromosome, build_one(chromosome)});
    }
    return state;
}
