#include "analysis/grm/GRMPruning.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <ostream>
#include <vector>

void GRMPruning::apply(Eigen::MatrixXd& matrix, Eigen::MatrixXf& counts,
                       const std::vector<int>& keep, double threshold, bool subset) {
    if (subset) {
        const Eigen::MatrixXd matrixBuffer(matrix);
        matrix.resize(keep.size(), keep.size());
        for (int i = 0; i < static_cast<int>(keep.size()); i++) {
            for (int j = 0; j <= i; j++) matrix(i, j) = matrixBuffer(keep[i], keep[j]);
        }
        const Eigen::MatrixXf countBuffer(counts);
        counts.resize(keep.size(), keep.size());
        for (int i = 0; i < static_cast<int>(keep.size()); i++) {
            for (int j = 0; j <= i; j++) counts(i, j) = countBuffer(keep[i], keep[j]);
        }
    }

    LOGGER << "\nThe off-diagonals that are < " << threshold << " are set to zero.\n"
           << std::endl;
    for (int i = 0; i < static_cast<int>(keep.size()); i++) {
        for (int j = 0; j < i; j++) {
            if (matrix(i, j) < threshold) matrix(i, j) = 0.0;
        }
    }
}
