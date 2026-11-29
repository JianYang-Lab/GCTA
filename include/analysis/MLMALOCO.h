#ifndef MLMALOCO_H
#define MLMALOCO_H

#include "analysis/MLMA.h"

#include <cstddef>
#include <functional>
#include <memory>
#include <utility>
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

    State build(const std::vector<int> &chromosomes, const Build &buildOne);

    template<typename Scalar>
    struct Evaluation {
        std::vector<int> markers;
        MLMA::Result<Scalar> association;
    };

    // Takes ownership of the state so every chromosome buffer is released before it
    // returns. The callback receives the leave-one-out GRM by value and the same
    // mutable prior vectors for every chromosome.
    template<typename Scalar, typename Evaluate>
    std::vector<Evaluation<Scalar>> evaluate(State state, const std::vector<int> &kp,
        unsigned long n, std::vector<double> &priorProportions,
        std::vector<double> &priorVariances, Evaluate evaluateOne)
    {
        std::vector<int> chromosomes(state.size());
        std::vector<float *> grms(state.size());
        std::vector<float> markerCounts(state.size());
        for(std::size_t c = 0; c < state.size(); c++) {
            chromosomes[c] = state[c].id;
            grms[c] = state[c].built.grm.get();
            markerCounts[c] = static_cast<float>(state[c].built.markerCount);
        }

        std::vector<Evaluation<Scalar>> evaluations(state.size());
        for(std::size_t c = 0; c < state.size(); c++) {
            evaluations[c].markers = state[c].built.markers;
            evaluations[c].association = evaluateOne(state[c].id,
                MLMA::makeLocoGrm<Scalar>(c, chromosomes, grms, markerCounts, kp, n),
                state[c].built.genotypes.get(), n, priorProportions, priorVariances);
        }
        return evaluations;
    }
}

#endif
