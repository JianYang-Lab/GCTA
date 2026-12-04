#pragma once

#include "analysis/mlma/MLMA.h"

#include <cstddef>
#include <functional>
#include <memory>
#include <vector>

namespace mlma_loco {
// Per-chromosome buffers are owned from creation until evaluate() returns.
struct Built {
    std::vector<int> markers_;
    unsigned long marker_count_;
    std::unique_ptr<float[]> grm_;
    std::unique_ptr<float[]> genotypes_;
};

struct Chromosome {
    int id_;
    Built built_;
};

using State = std::vector<Chromosome>;
using Build = std::function<Built(int)>;

State build(const std::vector<int>& chromosomes, const Build& build_one);

template <typename Scalar>
struct Evaluation {
    std::vector<int> markers_;
    mlma::Result<Scalar> association_;
};

// Takes ownership of the state so every chromosome buffer is released before it
// returns. The callback receives the leave-one-out GRM by value and the same
// mutable prior vectors for every chromosome.
template <typename Scalar, typename Evaluate>
std::vector<Evaluation<Scalar>> evaluate(State state, const std::vector<int>& kp,
                                         unsigned long num_indi, std::vector<double>& prior_proportions,
                                         std::vector<double>& prior_variances, Evaluate evaluate_one) {
    std::vector<int> chromosomes(state.size());
    std::vector<float*> grms(state.size());
    std::vector<float> marker_counts(state.size());
    for (std::size_t chromosome_index = 0; chromosome_index < state.size(); chromosome_index++) {
        chromosomes[chromosome_index] = state[chromosome_index].id_;
        grms[chromosome_index] = state[chromosome_index].built_.grm_.get();
        marker_counts[chromosome_index] = static_cast<float>(state[chromosome_index].built_.marker_count_);
    }

    std::vector<Evaluation<Scalar>> evaluations(state.size());
    for (std::size_t chromosome_index = 0; chromosome_index < state.size(); chromosome_index++) {
        evaluations[chromosome_index].markers_ = state[chromosome_index].built_.markers_;
        evaluations[chromosome_index].association_ = evaluate_one(state[chromosome_index].id_,
                                                                  mlma::make_loco_grm<Scalar>(chromosome_index, chromosomes, grms, marker_counts, kp, num_indi),
                                                                  state[chromosome_index].built_.genotypes_.get(), num_indi, prior_proportions, prior_variances);
    }
    return evaluations;
}
} // namespace mlma_loco
