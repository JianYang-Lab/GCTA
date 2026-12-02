#pragma once

#include "analysis/mlma/MLMA.h"

#include <cstddef>
#include <functional>
#include <memory>
#include <vector>

namespace MLMALOCO {
// Per-chromosome buffers are owned from creation until evaluate() returns.
struct Built {
    std::vector<int> markers;
    unsigned long markerCount;
    std::unique_ptr<float[]> grm;
    std::unique_ptr<float[]> genotypes;
};

struct Chromosome {
    int id;
    Built built;
};

using State = std::vector<Chromosome>;
using Build = std::function<Built(int)>;

State build(const std::vector<int>& chromosomes, const Build& buildOne);

template <typename Scalar>
struct Evaluation {
    std::vector<int> markers;
    MLMA::Result<Scalar> association;
};

// Takes ownership of the state so every chromosome buffer is released before it
// returns. The callback receives the leave-one-out GRM by value and the same
// mutable prior vectors for every chromosome.
template <typename Scalar, typename Evaluate>
std::vector<Evaluation<Scalar>> evaluate(State state, const std::vector<int>& kp,
                                         unsigned long numIndi, std::vector<double>& priorProportions,
                                         std::vector<double>& priorVariances, Evaluate evaluateOne) {
    std::vector<int> chromosomes(state.size());
    std::vector<float*> grms(state.size());
    std::vector<float> markerCounts(state.size());
    for (std::size_t chromosomeIndex = 0; chromosomeIndex < state.size(); chromosomeIndex++) {
        chromosomes[chromosomeIndex] = state[chromosomeIndex].id;
        grms[chromosomeIndex] = state[chromosomeIndex].built.grm.get();
        markerCounts[chromosomeIndex] = static_cast<float>(state[chromosomeIndex].built.markerCount);
    }

    std::vector<Evaluation<Scalar>> evaluations(state.size());
    for (std::size_t chromosomeIndex = 0; chromosomeIndex < state.size(); chromosomeIndex++) {
        evaluations[chromosomeIndex].markers = state[chromosomeIndex].built.markers;
        evaluations[chromosomeIndex].association = evaluateOne(state[chromosomeIndex].id,
                                                               MLMA::makeLocoGrm<Scalar>(chromosomeIndex, chromosomes, grms, markerCounts, kp, numIndi),
                                                               state[chromosomeIndex].built.genotypes.get(), numIndi, priorProportions, priorVariances);
    }
    return evaluations;
}
} // namespace MLMALOCO
