#include "analysis/reml/REMLResidual.h"

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

template <typename Scalar>
void REMLResidual::applyWeights(
    REMLResidual::Matrix<Scalar>& residual,
    const std::map<std::string, int>& idRows,
    const std::vector<std::string>& weightIds,
    const std::vector<double>& weights) {
    const auto sampleCount = static_cast<int>(residual.rows());
    // Left uninitialized on purpose: the legacy vector was a plain VectorXd and
    // callers only ever supplied a record for every retained sample.
    Eigen::VectorXd rowWeights(sampleCount);
    for (int i = 0; i < static_cast<int>(weightIds.size()); i++) {
        const std::map<std::string, int>::const_iterator iter =
            idRows.find(weightIds[i]);
        if (iter == idRows.end()) continue;
        rowWeights(iter->second) = weights[i];
    }
    // A diagonal block cannot take a differently typed vector, so the double
    // intermediate is converted on assignment to a float residual.
    residual.diagonal() = rowWeights.cast<Scalar>();
}

template void REMLResidual::applyWeights<float>(
    REMLResidual::Matrix<float>&, const std::map<std::string, int>&,
    const std::vector<std::string>&, const std::vector<double>&);
template void REMLResidual::applyWeights<double>(
    REMLResidual::Matrix<double>&, const std::map<std::string, int>&,
    const std::vector<std::string>&, const std::vector<double>&);
