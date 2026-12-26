#include "infra/matrix_inverse.h"
#include "infra/numeric_backend.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace matrix_operations {
namespace {

int narrow_lapack_int(Eigen::Index value, const char* name) {
    if (value > static_cast<Eigen::Index>(std::numeric_limits<int>::max())) {
        throw std::overflow_error(std::string("inverse_lu: ") + name + " exceeds the LP64 LAPACK index range");
    }
    return static_cast<int>(value);
}

} // namespace

// Accelerate lacks LAPACKE, so Eigen::PartialPivLU runs Eigen's own C++ path on
// macOS. Delegate dense double LU inversion to Accelerate's $NEWLAPACK
// dgetrf_/dgetri_ instead while keeping the exact determinant threshold of
// square_matrix_inverse.
bool inverse_lu(Eigen::MatrixXd& matrix, double& logdet) {
    const int size = narrow_lapack_int(matrix.rows(), "matrix.rows");
    if (size == 0) {
        logdet = 0.0;
        return true;
    }

    Eigen::MatrixXd factored = matrix;
    numeric_backend::BlasIndex dim = size;
    numeric_backend::BlasIndex info = 0;
    std::vector<numeric_backend::BlasIndex> ipiv(static_cast<std::size_t>(size));
    numeric_backend::getrf(&dim, &dim, factored.data(), &dim, ipiv.data(), &info);
    if (info != 0) return false;

    double det = 1.0;
    double abs_logdet = 0.0;
    for (int i = 0; i < size; i++) {
        const double diag = factored(i, i);
        det *= diag;
        abs_logdet += std::log(std::abs(diag));
    }
    // Positive acceptance rejects NaN just as square_matrix_inverse does.
    if (!(det >= 1e-10 || det <= -1e-10)) return false;

    numeric_backend::BlasIndex lwork = -1;
    double work_query = 0.0;
    numeric_backend::getri(&dim, factored.data(), &dim, ipiv.data(), &work_query, &lwork, &info);
    if (info != 0) return false;

    lwork = static_cast<numeric_backend::BlasIndex>(work_query);
    std::vector<double> work(static_cast<std::size_t>(lwork));
    numeric_backend::getri(&dim, factored.data(), &dim, ipiv.data(), work.data(), &lwork, &info);
    if (info != 0) return false;

    logdet = abs_logdet;
    matrix = std::move(factored);
    return true;
}

} // namespace matrix_operations
