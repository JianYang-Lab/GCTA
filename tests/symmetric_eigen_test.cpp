#include "infra/symmetric_eigen.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>

namespace {

int failures = 0;

void check(bool condition, const std::string& message) {
    if (condition) return;
    std::cerr << message << std::endl;
    failures++;
}

// A dyadic rational from a fixed 64-bit linear congruential sequence indexed
// by position: every platform draws the same values, so the matrices below are
// identical everywhere and the residual bound measures the solver alone.
double uniform_value(std::uint64_t position) {
    std::uint64_t state = position * 6364136223846793005ULL + 1442695040888963407ULL;
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state >> 11) / 9007199254740992.0;
}

Eigen::MatrixXd make_symmetric_matrix(Eigen::Index size) {
    Eigen::MatrixXd matrix(size, size);
    for (Eigen::Index row = 0; row < size; row++) {
        for (Eigen::Index column = 0; column <= row; column++) {
            const std::uint64_t position = static_cast<std::uint64_t>(row) * static_cast<std::uint64_t>(size) +
                                           static_cast<std::uint64_t>(column);
            const double value = uniform_value(position) - 0.5;
            matrix(row, column) = value;
            matrix(column, row) = value;
        }
    }
    return matrix;
}

// Checks the contract without another eigensolver as the oracle: ascending
// eigenvalues, orthonormal eigenvectors and A * V = V * Lambda. The routine
// reads the lower triangle only, so the oracle matrix mirrors it.
void check_decomposition(const Eigen::MatrixXd& matrix, const std::string& label) {
    const Eigen::MatrixXd symmetric(matrix.selfadjointView<Eigen::Lower>());
    const infra::SymmetricEigen decomposition = infra::symmetric_eigen(matrix);
    if (decomposition.eigenvalues_.size() != symmetric.rows() || decomposition.eigenvectors_.rows() != symmetric.rows() ||
        decomposition.eigenvectors_.cols() != symmetric.cols()) {
        check(false, label + ": unexpected decomposition size");
        return;
    }
    for (Eigen::Index index = 1; index < decomposition.eigenvalues_.size(); index++) {
        check(decomposition.eigenvalues_(index - 1) <= decomposition.eigenvalues_(index), label + ": eigenvalues are not ascending");
    }
    const Eigen::MatrixXd identity = Eigen::MatrixXd::Identity(symmetric.rows(), symmetric.cols());
    const double orthonormality = (decomposition.eigenvectors_.transpose() * decomposition.eigenvectors_ - identity).cwiseAbs().maxCoeff();
    check(orthonormality < 1e-10, label + ": eigenvectors are not orthonormal");
    const Eigen::MatrixXd residual = symmetric * decomposition.eigenvectors_ - decomposition.eigenvectors_ * decomposition.eigenvalues_.asDiagonal();
    check(residual.norm() <= 1e-10 * std::max(1.0, symmetric.norm()), label + ": A * V differs from V * Lambda");
}

// Matrices whose eigenpairs are known exactly.
void check_known_decompositions() {
    Eigen::MatrixXd diagonal = Eigen::MatrixXd::Zero(3, 3);
    diagonal(0, 0) = 2.0;
    diagonal(1, 1) = -1.0;
    diagonal(2, 2) = 0.5;
    const infra::SymmetricEigen values = infra::symmetric_eigen(diagonal);
    check(values.eigenvalues_.isApprox(Eigen::Vector3d(-1.0, 0.5, 2.0), 1e-12), "diagonal matrix: eigenvalues differ");

    Eigen::MatrixXd small(2, 2);
    small << 2.0, 1.0, 1.0, 2.0;
    const infra::SymmetricEigen analytic = infra::symmetric_eigen(small);
    check(analytic.eigenvalues_.isApprox(Eigen::Vector2d(1.0, 3.0), 1e-12), "2x2 matrix: eigenvalues differ");
    // The eigenvector of 1 is (1, -1) / sqrt(2) up to its sign.
    const double component = std::sqrt(0.5);
    check(std::abs(std::abs(analytic.eigenvectors_(0, 0)) - component) < 1e-12 &&
              std::abs(analytic.eigenvectors_(0, 0) + analytic.eigenvectors_(1, 0)) < 1e-12,
          "2x2 matrix: eigenvector of the first eigenvalue differs");
}

// Values that would move the spectrum if the upper triangle were read.
void check_lower_triangle_only() {
    Eigen::MatrixXd matrix = make_symmetric_matrix(10);
    for (Eigen::Index row = 0; row < matrix.rows(); row++) {
        for (Eigen::Index column = row + 1; column < matrix.cols(); column++) {
            matrix(row, column) = 1.0e6 + static_cast<double>(row * matrix.cols() + column);
        }
    }
    check_decomposition(matrix, "lower triangle only");
}

} // namespace

int main() {
    for (const Eigen::Index size : {1, 2, 3, 10, 64, 257}) {
        check_decomposition(make_symmetric_matrix(size), "size " + std::to_string(size));
    }
    // Repeated eigenvalues leave the eigenvectors underdetermined but must
    // still come back orthonormal.
    check_decomposition(Eigen::MatrixXd::Identity(10, 10), "identity matrix");
    check_known_decompositions();
    check_lower_triangle_only();
    if (failures != 0) return 1;
    std::cout << "symmetric_eigen tests passed" << std::endl;
    return 0;
}
