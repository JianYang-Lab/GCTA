#include "analysis/MLMALOCO.h"

#include <cstddef>
#include <vector>

MLMALOCO::State MLMALOCO::build(const std::vector<int>& chromosomes, const Build& buildOne) {
    State state;
    state.reserve(chromosomes.size());
    for (std::size_t c = 0; c < chromosomes.size(); c++) {
        state.push_back(Chromosome{chromosomes[c], buildOne(chromosomes[c])});
    }
    return state;
}
