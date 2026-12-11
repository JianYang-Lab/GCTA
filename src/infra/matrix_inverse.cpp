#include "infra/matrix_inverse.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <vector>

namespace matrix_operations {

bool inverse_llt(Eigen::MatrixXd& matrix, double& logdet) {
    int size = matrix.cols();
    // The flat index leaves int range above 46,340 rows.
    const std::size_t width = static_cast<std::size_t>(size);
    std::vector<double> values(width * width);
    for (std::size_t row = 0; row < width; row++) {
        for (std::size_t column = 0; column < width; column++) {
            values[row * width + column] = matrix(static_cast<Eigen::Index>(row), static_cast<Eigen::Index>(column));
        }
    }

    int info = 0;
    char uplo = 'L';
    numeric_backend::potrf(&uplo, &size, values.data(), &size, &info);
    if (info < 0) LOGGER.e(0, "Cholesky decomposition failed. Invalid values found in the matrix.\n");
    if (info > 0) return false;

    logdet = 0.0;
    for (std::size_t index = 0; index < width; index++) {
        const double diagonal = values[index * width + index];
        logdet += log(diagonal * diagonal);
    }
    numeric_backend::potri(&uplo, &size, values.data(), &size, &info);
    if (info < 0) LOGGER.e(0, "invalid values found in the variance-covariance (V) matrix.\n");
    if (info > 0) return false;

    for (std::size_t column = 0; column < width; column++) {
        for (std::size_t row = 0; row <= column; row++) {
            matrix(static_cast<Eigen::Index>(row), static_cast<Eigen::Index>(column)) =
                matrix(static_cast<Eigen::Index>(column), static_cast<Eigen::Index>(row)) = values[row * width + column];
        }
    }
    return true;
}

} // namespace matrix_operations
