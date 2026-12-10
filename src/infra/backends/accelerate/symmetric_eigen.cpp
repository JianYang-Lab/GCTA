#include "infra/symmetric_eigen.h"

#include "infra/Logger.h"
#include "infra/numeric_backend.h"

#include <cstddef>
#include <vector>

namespace infra {

SymmetricEigen symmetric_eigen(const Eigen::MatrixXd& matrix) {
    SymmetricEigen result;
    result.eigenvectors_ = matrix;
    numeric_backend::BlasIndex size = static_cast<numeric_backend::BlasIndex>(matrix.rows());
    result.eigenvalues_.resize(size);

    // dsyevd needs a floating-point and an integer workspace; a query with a
    // length of -1 reports their optimal sizes in the first entries.
    char jobz = 'V';
    char uplo = 'L';
    numeric_backend::BlasIndex info = 0;
    numeric_backend::BlasIndex lwork = -1;
    numeric_backend::BlasIndex liwork = -1;
    double work_query = 0.0;
    numeric_backend::BlasIndex iwork_query = 0;
    numeric_backend::syevd(&jobz, &uplo, &size, result.eigenvectors_.data(), &size, result.eigenvalues_.data(),
                           &work_query, &lwork, &iwork_query, &liwork, &info);
    if (info != 0) LOGGER.e(0, "the workspace query of the symmetric eigendecomposition failed.");

    lwork = static_cast<numeric_backend::BlasIndex>(work_query);
    liwork = iwork_query;
    std::vector<double> work(static_cast<std::size_t>(lwork));
    std::vector<numeric_backend::BlasIndex> iwork(static_cast<std::size_t>(liwork));
    numeric_backend::syevd(&jobz, &uplo, &size, result.eigenvectors_.data(), &size, result.eigenvalues_.data(),
                           work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) LOGGER.e(0, "the symmetric eigendecomposition failed to converge.");
    return result;
}

} // namespace infra
