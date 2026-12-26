#include "infra/symmetric_eigen.h"

#include "infra/Logger.h"
#include "infra/numeric_backend.h"

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace infra {
namespace {

// Apple's 2-stage tridiagonal reduction turns the Level-2 BLAS reduction into
// compute-bound Level-3 BLAS (AMX) for eigenvalues-only calls; below 512 rows
// the extra band-reduction overhead outweighs the gain on Apple Silicon.
constexpr numeric_backend::BlasIndex TWO_STAGE_THRESHOLD = 512;

numeric_backend::BlasIndex narrow_blas_index(Eigen::Index value, const char* name) {
    if (value > static_cast<Eigen::Index>(std::numeric_limits<numeric_backend::BlasIndex>::max())) {
        throw std::overflow_error(std::string("symmetric_eigen: ") + name + " exceeds the LP64 BLAS index range");
    }
    return static_cast<numeric_backend::BlasIndex>(value);
}

} // namespace

SymmetricEigen symmetric_eigen(const Eigen::MatrixXd& matrix) {
    SymmetricEigen result;
    if (matrix.rows() == 0) return result;
    numeric_backend::BlasIndex size = narrow_blas_index(matrix.rows(), "matrix.rows");
    result.eigenvectors_ = matrix;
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

Eigen::VectorXd symmetric_eigen_values(const Eigen::MatrixXd& matrix) {
    Eigen::VectorXd eigenvalues;
    if (matrix.rows() == 0) return eigenvalues;
    numeric_backend::BlasIndex size = narrow_blas_index(matrix.rows(), "matrix.rows");
    Eigen::MatrixXd scratch = matrix;
    eigenvalues.resize(size);

    char jobz = 'N';
    char uplo = 'L';
    numeric_backend::BlasIndex info = 0;
    numeric_backend::BlasIndex lwork = -1;
    numeric_backend::BlasIndex liwork = -1;
    double work_query = 0.0;
    numeric_backend::BlasIndex iwork_query = 0;
    const bool use_two_stage = size >= TWO_STAGE_THRESHOLD;
    if (use_two_stage) {
        numeric_backend::syevd_2stage(&jobz, &uplo, &size, scratch.data(), &size, eigenvalues.data(), &work_query,
                                      &lwork, &iwork_query, &liwork, &info);
    } else {
        numeric_backend::syevd(&jobz, &uplo, &size, scratch.data(), &size, eigenvalues.data(), &work_query, &lwork,
                               &iwork_query, &liwork, &info);
    }
    if (info != 0) LOGGER.e(0, "the workspace query of the symmetric eigendecomposition failed.");

    lwork = static_cast<numeric_backend::BlasIndex>(work_query);
    liwork = iwork_query;
    std::vector<double> work(static_cast<std::size_t>(lwork));
    std::vector<numeric_backend::BlasIndex> iwork(static_cast<std::size_t>(liwork));
    if (use_two_stage) {
        numeric_backend::syevd_2stage(&jobz, &uplo, &size, scratch.data(), &size, eigenvalues.data(), work.data(),
                                      &lwork, iwork.data(), &liwork, &info);
    } else {
        numeric_backend::syevd(&jobz, &uplo, &size, scratch.data(), &size, eigenvalues.data(), work.data(), &lwork,
                               iwork.data(), &liwork, &info);
    }
    if (info != 0) LOGGER.e(0, "the symmetric eigendecomposition failed to converge.");
    return eigenvalues;
}

SymmetricEigenFloat symmetric_eigen_float(const Eigen::MatrixXf& matrix) {
    SymmetricEigenFloat result;
    if (matrix.rows() == 0) return result;
    numeric_backend::BlasIndex size = narrow_blas_index(matrix.rows(), "matrix.rows");
    result.eigenvectors_ = matrix;
    result.eigenvalues_.resize(size);

    char jobz = 'V';
    char uplo = 'L';
    numeric_backend::BlasIndex info = 0;
    numeric_backend::BlasIndex lwork = -1;
    numeric_backend::BlasIndex liwork = -1;
    float work_query = 0.0f;
    numeric_backend::BlasIndex iwork_query = 0;
    numeric_backend::syevd_float(&jobz, &uplo, &size, result.eigenvectors_.data(), &size, result.eigenvalues_.data(),
                                 &work_query, &lwork, &iwork_query, &liwork, &info);
    if (info != 0) LOGGER.e(0, "the workspace query of the symmetric eigendecomposition failed.");

    lwork = static_cast<numeric_backend::BlasIndex>(work_query);
    liwork = iwork_query;
    std::vector<float> work(static_cast<std::size_t>(lwork));
    std::vector<numeric_backend::BlasIndex> iwork(static_cast<std::size_t>(liwork));
    numeric_backend::syevd_float(&jobz, &uplo, &size, result.eigenvectors_.data(), &size, result.eigenvalues_.data(),
                                 work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) LOGGER.e(0, "the symmetric eigendecomposition failed to converge.");
    return result;
}

Eigen::VectorXf symmetric_eigen_values_float(const Eigen::MatrixXf& matrix) {
    Eigen::VectorXf eigenvalues;
    if (matrix.rows() == 0) return eigenvalues;
    numeric_backend::BlasIndex size = narrow_blas_index(matrix.rows(), "matrix.rows");
    Eigen::MatrixXf scratch = matrix;
    eigenvalues.resize(size);

    char jobz = 'N';
    char uplo = 'L';
    numeric_backend::BlasIndex info = 0;
    numeric_backend::BlasIndex lwork = -1;
    numeric_backend::BlasIndex liwork = -1;
    float work_query = 0.0f;
    numeric_backend::BlasIndex iwork_query = 0;
    const bool use_two_stage = size >= TWO_STAGE_THRESHOLD;
    if (use_two_stage) {
        numeric_backend::syevd_2stage_float(&jobz, &uplo, &size, scratch.data(), &size, eigenvalues.data(), &work_query,
                                            &lwork, &iwork_query, &liwork, &info);
    } else {
        numeric_backend::syevd_float(&jobz, &uplo, &size, scratch.data(), &size, eigenvalues.data(), &work_query,
                                     &lwork, &iwork_query, &liwork, &info);
    }
    if (info != 0) LOGGER.e(0, "the workspace query of the symmetric eigendecomposition failed.");

    lwork = static_cast<numeric_backend::BlasIndex>(work_query);
    liwork = iwork_query;
    std::vector<float> work(static_cast<std::size_t>(lwork));
    std::vector<numeric_backend::BlasIndex> iwork(static_cast<std::size_t>(liwork));
    if (use_two_stage) {
        numeric_backend::syevd_2stage_float(&jobz, &uplo, &size, scratch.data(), &size, eigenvalues.data(), work.data(),
                                            &lwork, iwork.data(), &liwork, &info);
    } else {
        numeric_backend::syevd_float(&jobz, &uplo, &size, scratch.data(), &size, eigenvalues.data(), work.data(),
                                     &lwork, iwork.data(), &liwork, &info);
    }
    if (info != 0) LOGGER.e(0, "the symmetric eigendecomposition failed to converge.");
    return eigenvalues;
}

} // namespace infra
