#include "analysis/mlma/MLMALOCO.h"

#include <cstddef>
#include <vector>

MLMALOCO::State MLMALOCO::build(const std::vector<int>& chromosomes, const Build& buildOne) {
    State state;
    state.reserve(chromosomes.size());
    for (int chromosome : chromosomes) {
        state.push_back(Chromosome{chromosome, buildOne(chromosome)});
    }
    return state;
}
