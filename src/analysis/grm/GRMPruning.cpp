#include "analysis/grm/GRMPruning.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <ostream>
#include <vector>

void grm_pruning::apply(Eigen::MatrixXd& matrix, Eigen::MatrixXf& counts,
                        const std::vector<int>& keep, double threshold, bool subset) {
    const int num_kept = static_cast<int>(keep.size());
    if (subset) {
        const Eigen::MatrixXd matrix_buffer(matrix);
        matrix.resize(keep.size(), keep.size());
        for (int i = 0; i < num_kept; i++) {
            for (int j = 0; j <= i; j++) matrix(i, j) = matrix_buffer(keep[i], keep[j]);
        }
        const Eigen::MatrixXf count_buffer(counts);
        counts.resize(keep.size(), keep.size());
        for (int i = 0; i < num_kept; i++) {
            for (int j = 0; j <= i; j++) counts(i, j) = count_buffer(keep[i], keep[j]);
        }
    }

    LOGGER << "\nThe off-diagonals that are < " << threshold << " are set to zero.\n"
           << std::endl;
    for (int i = 0; i < num_kept; i++) {
        for (int j = 0; j < i; j++) {
            if (matrix(i, j) < threshold) matrix(i, j) = 0.0;
        }
    }
}
