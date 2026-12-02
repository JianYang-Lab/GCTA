#include "analysis/reml/REMLDiagonal.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <ostream>

template <typename Scalar>
void REMLDiagonal::normalizeToUnitDiagonal(REMLDiagonal::Matrix<Scalar>& matrix) {
    const double diag_mean = matrix.diagonal().mean();
    LOGGER << "Mean of diagonal elements of the GRM = " << diag_mean << std::endl;

    const auto sampleCount = static_cast<int>(matrix.rows());
    #pragma omp parallel for
    for (int i = 0; i < sampleCount; i++) {
        for (int j = 0; j <= i; j++) {
            matrix(i, j) /= matrix(i, i);
            matrix(j, i) = matrix(i, j);
        }
    }
}

template void REMLDiagonal::normalizeToUnitDiagonal<float>(
    REMLDiagonal::Matrix<float>&);
template void REMLDiagonal::normalizeToUnitDiagonal<double>(
    REMLDiagonal::Matrix<double>&);
