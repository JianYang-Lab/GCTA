#include "analysis/reml/REMLDiagonal.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <ostream>

template <typename Scalar>
void reml_diagonal::normalize_to_unit_diagonal(reml_diagonal::Matrix<Scalar>& matrix) {
    const double diag_mean = matrix.diagonal().mean();
    LOGGER << "Mean of diagonal elements of the GRM = " << diag_mean << std::endl;

    const auto sample_count = static_cast<int>(matrix.rows());
    #pragma omp parallel for
    for (int i = 0; i < sample_count; i++) {
        for (int j = 0; j <= i; j++) {
            matrix(i, j) /= matrix(i, i);
            matrix(j, i) = matrix(i, j);
        }
    }
}

template void reml_diagonal::normalize_to_unit_diagonal<float>(
    reml_diagonal::Matrix<float>&);
template void reml_diagonal::normalize_to_unit_diagonal<double>(
    reml_diagonal::Matrix<double>&);
