// Compare folded multiplication with a dense FP64 reference across odd/even sizes, in both precisions, and
// check that a right-hand side expression is accepted. The sizes start at one
// row, which has no bottom block, and cross the 512-row panel boundaries,
// including an empty final bottom panel (1025). Empty and malformed folded
// geometry and mismatched RHS rows fail or apply according to the public
// contract. The context overload must route to the same kernel: the default
// context, explicit one- and four-thread
// contexts agree to float precision on every backend, bit-identically under
// MKL (tests/backend/mkl/folded_product_mkl_test.cpp), and negative thread
// counts fail loudly.
#include "linalg/ExecutionContext.hpp"
#include "linalg/MakeSymmetric.h"
#include <Eigen/Dense>

#include <cstring>
#include <iostream>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace {

/// Fill the folded split of a dense symmetric matrix from its lower triangle,
/// in either precision. The buffers arrive zero-filled, so the packed diagonal
/// and the odd-n padding stay zero.
template <typename Packed, typename Cross, typename Diagonal>
void store_folded(int num_samples, int half, const Eigen::MatrixXf& dense, Packed& packed, Cross& cross,
                  Diagonal& diagonal) {
    for (int row = 0; row < num_samples; ++row) {
        for (int col = 0; col < row; ++col) {
            if (row < half) {
                packed(row, col) = dense(row, col);
            } else if (col < half) {
                cross(row - half, col) = dense(row, col);
            } else {
                packed(col - half, row - half) = dense(row, col);
            }
        }
    }
    diagonal = dense.diagonal().template cast<typename std::decay_t<Diagonal>::Scalar>();
}

/// Bitwise equality of two same-shaped dense matrices: the panel decomposition
/// of the folded kernel does not depend on the thread count.
template <typename Matrix>
bool bitwise_equal(const Matrix& first, const Matrix& second) {
    return first.size() == second.size() && first.rows() == second.rows() && first.cols() == second.cols() &&
           std::memcmp(first.data(), second.data(),
                       static_cast<std::size_t>(first.size()) * sizeof(typename Matrix::Scalar)) == 0;
}

template <typename Callable>
bool throws_invalid_argument(const Callable& callable) {
    try {
        callable();
    } catch (const std::invalid_argument&) {
        return true;
    } catch (...) {
    }
    return false;
}

bool rejects_folded_geometry(Eigen::Index packed_rows, Eigen::Index packed_cols, Eigen::Index cross_rows,
                             Eigen::Index cross_cols, Eigen::Index diagonal_size) {
    return throws_invalid_argument([&] {
        Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(packed_rows, packed_cols);
        Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(cross_rows, cross_cols);
        Eigen::VectorXf diagonal = Eigen::VectorXf::Zero(diagonal_size);
        (void)gcta_linalg::make_symmetric(std::move(packed), std::move(cross), std::move(diagonal));
    });
}

} // namespace

int main() {
    const auto empty_operator =
        gcta_linalg::make_symmetric(Eigen::MatrixXf(0, 0), Eigen::MatrixXf(0, 0), Eigen::VectorXf(0));
    const Eigen::MatrixXf empty_product = empty_operator->apply(Eigen::MatrixXf(0, 3));
    if (empty_operator->size() != 0 || empty_product.rows() != 0 || empty_product.cols() != 3) {
        std::cerr << "empty folded operator has inconsistent geometry\n";
        return 13;
    }

    // For n samples, h=ceil(n/2) and both folded matrices are exactly h by h.
    // Include n=0, non-square and wrong-h storage, short and oversized cross
    // blocks, and a diagonal whose length disagrees with the packed split.
    struct FoldedGeometry {
        Eigen::Index packed_rows_;
        Eigen::Index packed_cols_;
        Eigen::Index cross_rows_;
        Eigen::Index cross_cols_;
        Eigen::Index diagonal_size_;
    };
    const FoldedGeometry invalid_geometries[] = {
        {1, 1, 1, 1, 0},
        {2, 3, 2, 2, 4},
        {2, 2, 3, 3, 5},
        {3, 3, 2, 3, 5},
        {3, 3, 3, 2, 5},
        {3, 3, 4, 3, 5},
        {3, 3, 3, 4, 5},
        {3, 3, 3, 3, 7},
    };
    for (const FoldedGeometry& geometry : invalid_geometries) {
        if (!rejects_folded_geometry(geometry.packed_rows_, geometry.packed_cols_, geometry.cross_rows_,
                                     geometry.cross_cols_, geometry.diagonal_size_)) {
            std::cerr << "invalid folded geometry accepted: packed=" << geometry.packed_rows_ << 'x'
                      << geometry.packed_cols_ << " cross=" << geometry.cross_rows_ << 'x' << geometry.cross_cols_
                      << " diagonal=" << geometry.diagonal_size_ << '\n';
            return 14;
        }
    }

    Eigen::MatrixXd identity_packed = Eigen::MatrixXd::Zero(2, 2);
    Eigen::MatrixXd identity_cross = Eigen::MatrixXd::Zero(2, 2);
    Eigen::VectorXd identity_diagonal = Eigen::VectorXd::Ones(4);
    const auto rhs_operator = gcta_linalg::make_symmetric(std::move(identity_packed), std::move(identity_cross),
                                                          std::move(identity_diagonal));
    const Eigen::MatrixXd short_rhs = Eigen::MatrixXd::Zero(3, 2);
    const Eigen::MatrixXd long_rhs = Eigen::MatrixXd::Zero(5, 2);
    const auto rejects_rhs = [&](const auto& rhs) {
        return throws_invalid_argument([&] { (void)rhs_operator->apply(rhs); }) &&
               throws_invalid_argument([&] { (void)rhs_operator->apply(gcta_linalg::ExecutionContext{1}, rhs); });
    };
    if (!rejects_rhs(short_rhs) || !rejects_rhs(long_rhs) || !rejects_rhs(2.0 * short_rhs) ||
        !rejects_rhs(2.0 * long_rhs)) {
        std::cerr << "folded apply accepted an RHS row mismatch\n";
        return 15;
    }

    // 1023 and 1024 fill one panel, 1025 adds a second one without bottom
    // rows and 1027 a second one with them.
    for (const int num_samples : {1, 2, 5, 255, 256, 257, 259, 512, 513, 1023, 1024, 1025, 1027}) {
        const int half = (num_samples + 1) / 2;
        Eigen::MatrixXf dense = Eigen::MatrixXf::Random(num_samples, num_samples);
        dense = dense.selfadjointView<Eigen::Lower>().toDenseMatrix();
        Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(half, half);
        Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(half, half);
        Eigen::VectorXf diagonal(num_samples);
        store_folded(num_samples, half, dense, packed, cross, diagonal);
        Eigen::MatrixXf vectors = Eigen::MatrixXf::Random(num_samples, 13);
        const Eigen::MatrixXd reference = dense.cast<double>() * vectors.cast<double>();
        // The folded storage is consumed through the linked backend operator.
        const auto folded_operator =
            gcta_linalg::make_symmetric(std::move(packed), std::move(cross), std::move(diagonal));
        if (folded_operator->size() != num_samples) {
            std::cerr << "num_samples=" << num_samples << " folded size=" << folded_operator->size() << '\n';
            return 6;
        }
        const Eigen::MatrixXf product = folded_operator->apply(vectors);
        const double error = (product.cast<double>() - reference).norm() / reference.norm();
        if (!(error < 3e-6)) {
            std::cerr << "num_samples=" << num_samples << " relative error=" << error << '\n';
            return 1;
        }

        // Default, one- and four-thread contexts agree to float precision.
        const Eigen::MatrixXf single_thread =
            folded_operator->apply(gcta_linalg::ExecutionContext{1}, vectors);
        const Eigen::MatrixXf four_threads =
            folded_operator->apply(gcta_linalg::ExecutionContext{4}, vectors);
        const double single_error = (single_thread - product).norm() / product.norm();
        const double four_error = (four_threads - product).norm() / product.norm();
        if (!(single_error < 1e-4 && four_error < 1e-4)) {
            std::cerr << "num_samples=" << num_samples << " float context products differ: " << single_error << ", "
                      << four_error << '\n';
            return 7;
        }
        try {
            (void)folded_operator->apply(gcta_linalg::ExecutionContext{-1}, vectors);
            std::cerr << "num_samples=" << num_samples << " negative float threads accepted\n";
            return 8;
        } catch (const std::invalid_argument&) {
        }

        // The double instantiation reaches the same dense product in double precision.
        Eigen::MatrixXd packed_double = Eigen::MatrixXd::Zero(half, half);
        Eigen::MatrixXd cross_double = Eigen::MatrixXd::Zero(half, half);
        Eigen::VectorXd diagonal_double(num_samples);
        store_folded(num_samples, half, dense, packed_double, cross_double, diagonal_double);
        const Eigen::MatrixXd wide = Eigen::MatrixXd::Random(num_samples, 13);
        const Eigen::MatrixXd reference_double = dense.cast<double>() * wide;
        const auto wide_operator =
            gcta_linalg::make_symmetric(std::move(packed_double), std::move(cross_double), std::move(diagonal_double));
        if (wide_operator->size() != num_samples) {
            std::cerr << "num_samples=" << num_samples << " folded double size=" << wide_operator->size() << '\n';
            return 6;
        }
        Eigen::MatrixXd product_double = wide_operator->apply(wide);
        const double error_double = (product_double - reference_double).norm() / reference_double.norm();
        if (!(error_double < 1e-12)) {
            std::cerr << "num_samples=" << num_samples << " double relative error=" << error_double << '\n';
            return 4;
        }
        if (!bitwise_equal(product_double,
                           wide_operator->apply(gcta_linalg::ExecutionContext{1}, wide)) ||
            !bitwise_equal(product_double,
                           wide_operator->apply(gcta_linalg::ExecutionContext{4}, wide))) {
            std::cerr << "num_samples=" << num_samples << " double context products differ\n";
            return 9;
        }

        // An Eigen expression on the right is accepted and evaluated once,
        // with and without an explicit context.
        product_double = wide_operator->apply(2.0 * wide.leftCols(5));
        const Eigen::MatrixXd reference_scaled = dense.cast<double>() * (2.0 * wide.leftCols(5).cast<double>());
        const double error_scaled = (product_double - reference_scaled).norm() / reference_scaled.norm();
        if (!(error_scaled < 1e-12)) {
            std::cerr << "num_samples=" << num_samples << " expression relative error=" << error_scaled << '\n';
            return 5;
        }
        if (!bitwise_equal(product_double,
                           wide_operator->apply(gcta_linalg::ExecutionContext{4}, 2.0 * wide.leftCols(5)))) {
            std::cerr << "num_samples=" << num_samples << " context expression products differ\n";
            return 10;
        }

        // Negative thread counts fail for the double operator on matrices and
        // expressions alike.
        try {
            (void)wide_operator->apply(gcta_linalg::ExecutionContext{-1}, wide);
            std::cerr << "num_samples=" << num_samples << " negative double matrix threads accepted\n";
            return 11;
        } catch (const std::invalid_argument&) {
        }
        try {
            (void)wide_operator->apply(gcta_linalg::ExecutionContext{-1}, 2.0 * wide.leftCols(5));
            std::cerr << "num_samples=" << num_samples << " negative double expression threads accepted\n";
            return 12;
        } catch (const std::invalid_argument&) {
        }
    }
    return 0;
}
