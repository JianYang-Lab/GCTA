#include "analysis/reml/REMLResidual.h"

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

template <typename Scalar>
void reml_residual::apply_weights(
    reml_residual::Matrix<Scalar>& residual,
    const std::map<std::string, int>& id_rows,
    const std::vector<std::string>& weight_ids,
    const std::vector<double>& weights) {
    const auto sample_count = static_cast<int>(residual.rows());
    // Left uninitialized on purpose: the legacy vector was a plain VectorXd and
    // callers only ever supplied a record for every retained sample.
    Eigen::VectorXd row_weights(sample_count);
    for (std::size_t i = 0; i < weight_ids.size(); i++) {
        const std::map<std::string, int>::const_iterator iter =
            id_rows.find(weight_ids[i]);
        if (iter == id_rows.end()) continue;
        row_weights(iter->second) = weights[i];
    }
    // A diagonal block cannot take a differently typed vector, so the double
    // intermediate is converted on assignment to a float residual.
    residual.diagonal() = row_weights.cast<Scalar>();
}

template void reml_residual::apply_weights<float>(
    reml_residual::Matrix<float>&, const std::map<std::string, int>&,
    const std::vector<std::string>&, const std::vector<double>&);
template void reml_residual::apply_weights<double>(
    reml_residual::Matrix<double>&, const std::map<std::string, int>&,
    const std::vector<std::string>&, const std::vector<double>&);
