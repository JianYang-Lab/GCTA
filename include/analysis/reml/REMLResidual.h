#pragma once

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

namespace reml_residual {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

// Replaces the diagonal of residual with the weight of every retained
// sample while leaving all off-diagonal entries untouched. weight_ids is
// walked in file order: an ID absent from id_rows is skipped, and a later
// record for the same ID overwrites the earlier weight. Weights are used as
// read, without inversion, centering or rescaling. Every row must be
// covered by a record because the intermediate is left uninitialized, just
// like the legacy VectorXd, so an uncovered row would read indeterminate
// memory.
template <typename Scalar>
void apply_weights(Matrix<Scalar>& residual,
                   const std::map<std::string, int>& id_rows,
                   const std::vector<std::string>& weight_ids,
                   const std::vector<double>& weights);

extern template void apply_weights<float>(
    Matrix<float>&, const std::map<std::string, int>&,
    const std::vector<std::string>&, const std::vector<double>&);
extern template void apply_weights<double>(
    Matrix<double>&, const std::map<std::string, int>&,
    const std::vector<std::string>&, const std::vector<double>&);
} // namespace reml_residual
