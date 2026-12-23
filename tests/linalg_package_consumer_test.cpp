// Consumes an installed gcta_linalg package the way an external project
// does: through gcta::linalg alone, with the package interface supplying the
// Eigen definitions, the target architecture flag and the math library. The
// program exchanges Eigen objects with the library in both directions, which
// is the boundary a mismatched interface breaks first.
#include "linalg/Buffer.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "linalg/Syrk.h"
#include <Eigen/Dense>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

namespace numeric_backend {
// Defined by the numeric backend the package was built with.
extern std::string current_name;
} // namespace numeric_backend

namespace {

constexpr double TOLERANCE = 1e-12;

// [[1, 3], [2, 4]] times [[5, 7], [6, 8]] is [[23, 31], [34, 46]].
bool check_gemm() {
    gcta_linalg::Buffer<double> lhs(2, 2);
    gcta_linalg::Buffer<double> rhs(2, 2);
    gcta_linalg::Buffer<double> product(2, 2);
    lhs.view().map() << 1.0, 3.0, 2.0, 4.0;
    rhs.view().map() << 5.0, 7.0, 6.0, 8.0;
    gcta_linalg::gemm(gcta_linalg::ExecutionContext{}, lhs.const_view(), rhs.const_view(), product.view());
    Eigen::MatrixXd expected(2, 2);
    expected << 23.0, 31.0, 34.0, 46.0;
    return (product.view().map() - expected).cwiseAbs().maxCoeff() < TOLERANCE;
}

// The lower triangle of A A^T for A with the columns (1, 2, 3) and (4, 5, 6).
bool check_syrk_lower() {
    gcta_linalg::Buffer<double> input(3, 2);
    gcta_linalg::Buffer<double> product(3, 3);
    input.view().map() << 1.0, 4.0, 2.0, 5.0, 3.0, 6.0;
    gcta_linalg::syrk_lower(gcta_linalg::ExecutionContext{}, input.const_view(), product.view());
    const Eigen::MatrixXd lower = product.view().map().triangularView<Eigen::Lower>();
    return std::fabs(lower(0, 0) - 17.0) < TOLERANCE && std::fabs(lower(1, 0) - 22.0) < TOLERANCE &&
           std::fabs(lower(2, 0) - 27.0) < TOLERANCE && std::fabs(lower(1, 1) - 29.0) < TOLERANCE &&
           std::fabs(lower(2, 1) - 36.0) < TOLERANCE && std::fabs(lower(2, 2) - 45.0) < TOLERANCE;
}

// [[2, 1], [1, 2]] has the eigenvalues 1 and 3.
bool check_symmetric_eigen() {
    Eigen::MatrixXd matrix(2, 2);
    matrix << 2.0, 1.0, 1.0, 2.0;
    const gcta_linalg::SymmetricEigenResult decomposed =
        gcta_linalg::symmetric_eigen(gcta_linalg::ExecutionContext{}, matrix);
    if (std::fabs(decomposed.eigenvalues_(0) - 1.0) > TOLERANCE ||
        std::fabs(decomposed.eigenvalues_(1) - 3.0) > TOLERANCE) {
        return false;
    }
    // Every column of the eigenvector matrix has to satisfy A v = lambda v.
    for (Eigen::Index column = 0; column < decomposed.eigenvectors_.cols(); ++column) {
        const Eigen::VectorXd residual = matrix * decomposed.eigenvectors_.col(column) -
                                         decomposed.eigenvalues_(column) * decomposed.eigenvectors_.col(column);
        if (residual.norm() > TOLERANCE) {
            return false;
        }
    }
    return true;
}

// [[4, 2], [2, 3]] inverts to [[0.375, -0.25], [-0.25, 0.5]] with the log determinant log(8).
bool check_cholesky_inverse() {
    Eigen::MatrixXd matrix(2, 2);
    matrix << 4.0, 2.0, 2.0, 3.0;
    double logdet = 0.0;
    if (!gcta_linalg::cholesky_inverse(gcta_linalg::ExecutionContext{}, matrix, logdet)) {
        return false;
    }
    Eigen::MatrixXd expected(2, 2);
    expected << 0.375, -0.25, -0.25, 0.5;
    return (matrix - expected).cwiseAbs().maxCoeff() < TOLERANCE && std::fabs(logdet - std::log(8.0)) < TOLERANCE;
}

} // namespace

int main() {
    const bool gemm_ok = check_gemm();
    const bool syrk_ok = check_syrk_lower();
    const bool eigen_ok = check_symmetric_eigen();
    const bool cholesky_ok = check_cholesky_inverse();
    std::cout << "gcta_linalg package consumer: backend=" << numeric_backend::current_name << " gemm=" << gemm_ok
              << " syrk=" << syrk_ok << " eigen=" << eigen_ok << " cholesky=" << cholesky_ok << std::endl;
    if (!(gemm_ok && syrk_ok && eigen_ok && cholesky_ok)) {
        std::cerr << "an operator of the installed gcta_linalg package returned a wrong result" << std::endl;
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
