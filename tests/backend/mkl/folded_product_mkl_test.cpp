// The MKL folded float kernel's panel decomposition does not depend on the
// thread count, so the default, one- and four-thread contexts must multiply
// bit-identically for every size that crosses a panel boundary; every backend
// agrees with the default context to float precision
// (tests/folded_product_test.cpp).
#include "linalg/ExecutionContext.hpp"
#include "linalg/MakeSymmetric.h"
#include <Eigen/Dense>

#include <cstring>
#include <iostream>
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

} // namespace

int main() {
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
        // The folded storage is consumed through the linked backend operator.
        const auto folded_operator =
            gcta_linalg::make_symmetric(std::move(packed), std::move(cross), std::move(diagonal));
        if (folded_operator->size() != num_samples) {
            std::cerr << "num_samples=" << num_samples << " folded size=" << folded_operator->size() << '\n';
            return 6;
        }
        const Eigen::MatrixXf product = folded_operator->apply(vectors);
        const Eigen::MatrixXf single_thread =
            folded_operator->apply(gcta_linalg::ExecutionContext{1}, vectors);
        const Eigen::MatrixXf four_threads =
            folded_operator->apply(gcta_linalg::ExecutionContext{4}, vectors);
        if (!bitwise_equal(product, single_thread) || !bitwise_equal(product, four_threads)) {
            std::cerr << "num_samples=" << num_samples << " float context products differ\n";
            return 7;
        }
    }
    std::cout << "folded_product_mkl_test: all checks passed\n";
    return 0;
}
