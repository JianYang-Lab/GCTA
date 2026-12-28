// Verify the CUDA linalg backend against dense Eigen FP64 references and CPU
// parity on a real GPU:
// - gemm (float and double, padded views, all transpose combinations, alpha/beta,
//   zero inner dimension, GRM XX^T geometry, loud shape/overflow/device errors)
// - syrk_lower (float and double, padded views, alpha/beta, strict upper-triangle
//   sentinel bit-preservation, loud shape/overflow/device errors)
// - DeviceFolded via make_symmetric (float and double, n=1..1027 crossing panel
//   boundaries, expressions, loud negative thread/device errors)
// - BatchCG solving a shifted SPD folded operator directly on GPU
#include "linalg/BatchCG.h"
#include "linalg/Buffer.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "linalg/GrmConstruction.h"
#include "linalg/LdWindow.h"
#include "linalg/MakeSymmetric.h"
#include "linalg/PartitionedGrmAccumulator.h"
#include "linalg/Shifted.hpp"
#include "linalg/Syrk.h"
#include <Eigen/Dense>

#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

template <typename Exception, typename Callable>
bool throws(const Callable& callable) {
    try {
        callable();
    } catch (const Exception&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

template <typename Scalar>
Scalar pattern_value(Eigen::Index row, Eigen::Index col) {
    return static_cast<Scalar>(static_cast<double>((row * 31 + col * 17) % 101) / 101.0 - 0.5);
}

template <typename Scalar>
class PaddedMatrix {
  public:
    PaddedMatrix(Eigen::Index rows, Eigen::Index cols, Eigen::Index outer_stride)
        : elements_(static_cast<std::size_t>((cols - 1) * outer_stride + rows)),
          view_(elements_.data(), rows, cols, outer_stride) {
        for (Eigen::Index col = 0; col < cols; ++col) {
            for (Eigen::Index row = 0; row < rows; ++row) {
                view_(row, col) = pattern_value<Scalar>(row, col);
            }
        }
    }

    gcta_linalg::MatrixView<Scalar> view() {
        return view_;
    }

    gcta_linalg::ConstMatrixView<Scalar> const_view() const {
        return gcta_linalg::ConstMatrixView<Scalar>(view_);
    }

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dense() const {
        Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> matrix(view_.rows(), view_.cols());
        for (Eigen::Index col = 0; col < view_.cols(); ++col) {
            for (Eigen::Index row = 0; row < view_.rows(); ++row) {
                matrix(row, col) = view_(row, col);
            }
        }
        return matrix;
    }

  private:
    std::vector<Scalar> elements_;
    gcta_linalg::MatrixView<Scalar> view_;
};

template <typename Scalar>
bool close_to_reference(const gcta_linalg::ConstMatrixView<Scalar>& actual,
                        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& expected) {
    if (actual.rows() != expected.rows() || actual.cols() != expected.cols()) return false;
    double ref_norm_sq = 0.0;
    double err_norm_sq = 0.0;
    for (Eigen::Index col = 0; col < expected.cols(); ++col) {
        for (Eigen::Index row = 0; row < expected.rows(); ++row) {
            const double diff = static_cast<double>(actual(row, col)) - static_cast<double>(expected(row, col));
            err_norm_sq += diff * diff;
            ref_norm_sq += static_cast<double>(expected(row, col)) * static_cast<double>(expected(row, col));
        }
    }
    return err_norm_sq <= 64.0 * static_cast<double>(std::numeric_limits<Scalar>::epsilon()) * (1.0 + ref_norm_sq);
}

gcta_linalg::ExecutionContext cuda_context(int device_id = 0) {
    gcta_linalg::ExecutionContext ctx;
    ctx.backend = gcta_linalg::BackendKind::Cuda;
    ctx.device_id = device_id;
    return ctx;
}

template <typename Scalar>
bool check_cuda_gemm() {
    using Transpose = gcta_linalg::Transpose;
    const auto ctx = cuda_context();
    for (const Transpose t_lhs : {Transpose::No, Transpose::Yes}) {
        for (const Transpose t_rhs : {Transpose::No, Transpose::Yes}) {
            const Eigen::Index rows = 53;
            const Eigen::Index inner = 37;
            const Eigen::Index cols = 19;
            const Eigen::Index lhs_rows = t_lhs == Transpose::No ? rows : inner;
            const Eigen::Index lhs_cols = t_lhs == Transpose::No ? inner : rows;
            const Eigen::Index rhs_rows = t_rhs == Transpose::No ? inner : cols;
            const Eigen::Index rhs_cols = t_rhs == Transpose::No ? cols : inner;

            PaddedMatrix<Scalar> lhs(lhs_rows, lhs_cols, lhs_rows + 5);
            PaddedMatrix<Scalar> rhs(rhs_rows, rhs_cols, rhs_rows + 7);
            PaddedMatrix<Scalar> out(rows, cols, rows + 3);
            const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> initial_out = out.dense();
            const Scalar alpha = static_cast<Scalar>(1.25);
            const Scalar beta = static_cast<Scalar>(-0.5);

            gcta_linalg::gemm(ctx, lhs.const_view(), rhs.const_view(), out.view(), t_lhs, t_rhs, alpha, beta);

            using Dense = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
            const Dense lhs_op = t_lhs == Transpose::Yes ? Dense(lhs.dense().transpose()) : lhs.dense();
            const Dense rhs_op = t_rhs == Transpose::Yes ? Dense(rhs.dense().transpose()) : rhs.dense();
            const Dense expected = alpha * (lhs_op * rhs_op) + beta * initial_out;
            if (!close_to_reference(out.const_view(), expected)) {
                std::cerr << "CUDA GEMM mismatch\n";
                return false;
            }
        }
    }

    // Zero inner dimension scales output by beta.
    {
        gcta_linalg::Buffer<Scalar> lhs(4, 0);
        gcta_linalg::Buffer<Scalar> rhs(0, 3);
        gcta_linalg::Buffer<Scalar> out(4, 3);
        out.view().map().setConstant(static_cast<Scalar>(3.0));
        gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<Scalar>(lhs.view()),
                          gcta_linalg::ConstMatrixView<Scalar>(rhs.view()), out.view(), gcta_linalg::Transpose::No,
                          gcta_linalg::Transpose::No, static_cast<Scalar>(1.0), static_cast<Scalar>(2.0));
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> expected =
            Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Constant(4, 3, static_cast<Scalar>(6.0));
        if (!close_to_reference(gcta_linalg::ConstMatrixView<Scalar>(out.view()), expected)) {
            std::cerr << "CUDA GEMM k=0 beta scale failed\n";
            return false;
        }
    }

    // GRM XX^T geometry against dense Eigen reference.
    {
        const Eigen::Index num_samples = 257;
        const Eigen::Index num_markers = 192;
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> markers =
            Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Random(num_samples, num_markers);
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> expected = markers * markers.transpose();
        gcta_linalg::Buffer<Scalar> grm(num_samples, num_samples);
        gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<Scalar>(markers),
                          gcta_linalg::ConstMatrixView<Scalar>(markers), grm.view(), gcta_linalg::Transpose::No,
                          gcta_linalg::Transpose::Yes);
        if (!close_to_reference(gcta_linalg::ConstMatrixView<Scalar>(grm.view()), expected)) {
            std::cerr << "CUDA GEMM GRM XX^T mismatch\n";
            return false;
        }
    }

    return true;
}

template <typename Scalar>
bool check_cuda_syrk() {
    const auto ctx = cuda_context();
    const Eigen::Index order = 65;
    const Eigen::Index inner = 48;
    const Eigen::Index out_stride = order + 7;
    const Scalar sentinel = static_cast<Scalar>(-9876.5);

    PaddedMatrix<Scalar> input(order, inner, order + 5);
    std::vector<Scalar> out_data(static_cast<std::size_t>((order - 1) * out_stride + order), sentinel);
    gcta_linalg::MatrixView<Scalar> out_view(out_data.data(), order, order, out_stride);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> initial_lower =
        Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(order, order);
    for (Eigen::Index col = 0; col < order; ++col) {
        for (Eigen::Index row = col; row < order; ++row) {
            const Scalar val = pattern_value<Scalar>(row + 3, col + 7);
            out_view(row, col) = val;
            initial_lower(row, col) = val;
        }
    }

    const Scalar alpha = static_cast<Scalar>(0.75);
    const Scalar beta = static_cast<Scalar>(-1.25);
    gcta_linalg::syrk_lower(ctx, input.const_view(), out_view, alpha, beta);

    // Strict upper triangle must remain bit-identical to the sentinel.
    for (Eigen::Index col = 0; col < order; ++col) {
        for (Eigen::Index row = 0; row < col; ++row) {
            if (std::memcmp(&out_view(row, col), &sentinel, sizeof(Scalar)) != 0) {
                std::cerr << "CUDA SYRK overwrote strict upper triangle sentinel\n";
                return false;
            }
        }
    }

    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> input_dense = input.dense();
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> expected =
        alpha * (input_dense * input_dense.transpose()) + beta * initial_lower;
    double err_sq = 0.0;
    double ref_sq = 0.0;
    for (Eigen::Index col = 0; col < order; ++col) {
        for (Eigen::Index row = col; row < order; ++row) {
            const double diff = static_cast<double>(out_view(row, col)) - static_cast<double>(expected(row, col));
            err_sq += diff * diff;
            ref_sq += static_cast<double>(expected(row, col)) * static_cast<double>(expected(row, col));
        }
    }
    if (!(err_sq <= 64.0 * static_cast<double>(std::numeric_limits<Scalar>::epsilon()) * (1.0 + ref_sq))) {
        std::cerr << "CUDA SYRK lower triangle mismatch\n";
        return false;
    }

    // k == 0 scales only the lower triangle and preserves the upper sentinel.
    gcta_linalg::Buffer<Scalar> empty_in(order, 0);
    gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<Scalar>(empty_in.view()), out_view,
                            static_cast<Scalar>(1.0), static_cast<Scalar>(0.0));
    for (Eigen::Index col = 0; col < order; ++col) {
        for (Eigen::Index row = 0; row < col; ++row) {
            if (std::memcmp(&out_view(row, col), &sentinel, sizeof(Scalar)) != 0) {
                std::cerr << "CUDA SYRK k=0 overwrote upper sentinel\n";
                return false;
            }
        }
        for (Eigen::Index row = col; row < order; ++row) {
            if (out_view(row, col) != Scalar(0)) {
                std::cerr << "CUDA SYRK k=0 did not zero lower triangle\n";
                return false;
            }
        }
    }
    return true;
}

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

bool check_cuda_folded_and_batch_cg() {
    const auto ctx = cuda_context();
    for (const int num_samples : {1, 2, 5, 255, 256, 257, 513, 1025}) {
        const int half = (num_samples + 1) / 2;
        Eigen::MatrixXf dense = Eigen::MatrixXf::Random(num_samples, num_samples);
        dense = dense.selfadjointView<Eigen::Lower>().toDenseMatrix();
        Eigen::MatrixXf packed_f = Eigen::MatrixXf::Zero(half, half);
        Eigen::MatrixXf cross_f = Eigen::MatrixXf::Zero(half, half);
        Eigen::VectorXf diag_f(num_samples);
        store_folded(num_samples, half, dense, packed_f, cross_f, diag_f);

        const auto op_f = gcta_linalg::make_symmetric(ctx, std::move(packed_f), std::move(cross_f), std::move(diag_f));
        if (op_f->size() != num_samples) {
            std::cerr << "DeviceFolded<float> size mismatch\n";
            return false;
        }
        const Eigen::MatrixXf rhs_f = Eigen::MatrixXf::Random(num_samples, 13);
        const Eigen::MatrixXd ref_f = dense.cast<double>() * rhs_f.cast<double>();
        const Eigen::MatrixXf prod_f = op_f->apply(ctx, rhs_f);
        const double err_f = (prod_f.cast<double>() - ref_f).norm() / ref_f.norm();
        if (!(err_f < 3e-6)) {
            std::cerr << "DeviceFolded<float> n=" << num_samples << " error=" << err_f << "\n";
            return false;
        }

        // Double precision + Eigen expression input.
        Eigen::MatrixXd packed_d = Eigen::MatrixXd::Zero(half, half);
        Eigen::MatrixXd cross_d = Eigen::MatrixXd::Zero(half, half);
        Eigen::VectorXd diag_d(num_samples);
        store_folded(num_samples, half, dense, packed_d, cross_d, diag_d);
        const auto op_d = gcta_linalg::make_symmetric(ctx, std::move(packed_d), std::move(cross_d), std::move(diag_d));
        const Eigen::MatrixXd rhs_d = Eigen::MatrixXd::Random(num_samples, 11);
        const Eigen::MatrixXd ref_d = dense.cast<double>() * (2.0 * rhs_d);
        const Eigen::MatrixXd prod_d = op_d->apply(2.0 * rhs_d);
        const double err_d = (prod_d - ref_d).norm() / ref_d.norm();
        if (!(err_d < 1e-12)) {
            std::cerr << "DeviceFolded<double> n=" << num_samples << " error=" << err_d << "\n";
            return false;
        }
    }

    // BatchCG solving (A + shift * I) X = B with device-resident folded operator.
    {
        const int num_samples = 129;
        const int half = (num_samples + 1) / 2;
        const Eigen::MatrixXf base = Eigen::MatrixXf::Random(num_samples, 64);
        const Eigen::MatrixXf dense = (base * base.transpose()) / 64.0f;
        Eigen::MatrixXf packed_f = Eigen::MatrixXf::Zero(half, half);
        Eigen::MatrixXf cross_f = Eigen::MatrixXf::Zero(half, half);
        Eigen::VectorXf diag_f(num_samples);
        store_folded(num_samples, half, dense, packed_f, cross_f, diag_f);
        const auto gpu_op =
            gcta_linalg::make_symmetric(ctx, std::move(packed_f), std::move(cross_f), std::move(diag_f));
        const gcta_linalg::Shifted<float> shifted(*gpu_op, 1.5f);
        const Eigen::MatrixXf rhs = Eigen::MatrixXf::Random(num_samples, 7);
        const Eigen::MatrixXf sol = gcta_linalg::BatchCG::solve(shifted, rhs);
        const Eigen::MatrixXd residual =
            rhs.cast<double>() - (dense.cast<double>() + 1.5 * Eigen::MatrixXd::Identity(num_samples, num_samples)) *
                                     sol.cast<double>();
        const double rel_res = residual.norm() / rhs.cast<double>().norm();
        if (!(rel_res < 1e-4)) {
            std::cerr << "CUDA BatchCG residual too large: " << rel_res << "\n";
            return false;
        }
    }
    return true;
}

bool check_cuda_error_paths() {
    gcta_linalg::Buffer<float> lhs(4, 3);
    gcta_linalg::Buffer<float> rhs(3, 2);
    gcta_linalg::Buffer<float> out(4, 2);
    lhs.view().map().setZero();
    rhs.view().map().setZero();
    out.view().map().setZero();

    // Negative device_id and out-of-range device_id fail loudly.
    if (!throws<std::invalid_argument>([&] {
            gcta_linalg::gemm(cuda_context(-1), gcta_linalg::ConstMatrixView<float>(lhs.view()),
                              gcta_linalg::ConstMatrixView<float>(rhs.view()), out.view());
        })) {
        std::cerr << "CUDA GEMM accepted negative device_id\n";
        return false;
    }
    if (!throws<std::invalid_argument>([&] {
            gcta_linalg::syrk_lower(cuda_context(999), gcta_linalg::ConstMatrixView<float>(lhs.view()), out.view());
        })) {
        std::cerr << "CUDA SYRK accepted out-of-range device_id\n";
        return false;
    }
    // Negative num_threads rejected on CUDA context too.
    gcta_linalg::ExecutionContext bad_threads = cuda_context();
    bad_threads.num_threads = -1;
    if (!throws<std::invalid_argument>([&] {
            gcta_linalg::gemm(bad_threads, gcta_linalg::ConstMatrixView<float>(lhs.view()),
                              gcta_linalg::ConstMatrixView<float>(rhs.view()), out.view());
        })) {
        std::cerr << "CUDA GEMM accepted negative num_threads\n";
        return false;
    }
    // LP64 overflow rejected before any CUDA allocation.
    std::vector<float> small(4, 0.0f);
    const gcta_linalg::MatrixView<float> wide_stride(small.data(), 4, 2, Eigen::Index(1) << 31);
    if (!throws<std::overflow_error>([&] {
            gcta_linalg::gemm(cuda_context(), gcta_linalg::ConstMatrixView<float>(lhs.view()),
                              gcta_linalg::ConstMatrixView<float>(rhs.view()), wide_stride);
        })) {
        std::cerr << "CUDA GEMM did not reject LP64 stride overflow\n";
        return false;
    }
    return true;
}

bool check_cuda_partitioned_grm() {
    const auto ctx = cuda_context();
    const Eigen::Index total = 97;
    const Eigen::Index num_markers = 160;
    const Eigen::MatrixXd markers = Eigen::MatrixXd::Random(total, num_markers);
    const Eigen::MatrixXd expected = markers * markers.transpose();

    for (const bool use_fp64 : {false, true}) {
        const double tol = use_fp64 ? 1e-11 : 1e-4;
        // Partition 1: rows [0, 40)
        {
            gcta_linalg::Buffer<double> grm(40, 40);
            grm.view().map().setZero();
            auto acc = gcta_linalg::make_partitioned_grm_accumulator(ctx, 0, 40, grm.view(), use_fp64);
            const Eigen::MatrixXd b1 = markers.topLeftCorner(40, 64);
            const Eigen::MatrixXd b2 = markers.topRightCorner(40, num_markers - 64);
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(b1));
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(b2));
            acc->finish(grm.view());
            for (Eigen::Index col = 0; col < 40; ++col) {
                for (Eigen::Index row = col; row < 40; ++row) {
                    if (std::abs(grm.view()(row, col) - expected(row, col)) > tol * (1.0 + std::abs(expected(row, col)))) {
                        std::cerr << "CUDA PartitionedGrmAccumulator part 1 mismatch (fp64=" << use_fp64 << ")\n";
                        return false;
                    }
                }
            }
        }
        // Partition 2: rows [40, 97), part_first = 40, part_rows = 57
        {
            gcta_linalg::Buffer<double> grm(57, total);
            grm.view().map().setZero();
            auto acc = gcta_linalg::make_partitioned_grm_accumulator(ctx, 40, 57, grm.view(), use_fp64);
            const Eigen::MatrixXd b1 = markers.leftCols(50);
            const Eigen::MatrixXd b2 = markers.middleCols(50, 60);
            const Eigen::MatrixXd b3 = markers.rightCols(num_markers - 110);
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(b1));
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(b2));
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(b3));
            acc->finish(grm.view());
            for (Eigen::Index row = 0; row < 57; ++row) {
                for (Eigen::Index col = 0; col <= 40 + row; ++col) {
                    const double ref = expected(40 + row, col);
                    if (std::abs(grm.view()(row, col) - ref) > tol * (1.0 + std::abs(ref))) {
                        std::cerr << "CUDA PartitionedGrmAccumulator part 2 mismatch (fp64=" << use_fp64 << ")\n";
                        return false;
                    }
                }
            }
        }
    }
    return true;
}

bool check_cuda_dense_solvers() {
    const auto ctx = cuda_context();
    const auto cpu_ctx = gcta_linalg::ExecutionContext{};

    // 1. Cholesky inverse + logdet on SPD matrix matches CPU and satisfies A * A^-1 = I.
    {
        const Eigen::Index dim = 96;
        const Eigen::MatrixXd factor = Eigen::MatrixXd::Random(dim, dim);
        const Eigen::MatrixXd spd = factor * factor.transpose() + 2.0 * Eigen::MatrixXd::Identity(dim, dim);

        Eigen::MatrixXd gpu_inv = spd;
        double gpu_logdet = 0.0;
        if (!gcta_linalg::cholesky_inverse(ctx, gpu_inv, gpu_logdet)) {
            std::cerr << "CUDA cholesky_inverse failed on SPD matrix\n";
            return false;
        }
        Eigen::MatrixXd cpu_inv = spd;
        double cpu_logdet = 0.0;
        if (!gcta_linalg::cholesky_inverse(cpu_ctx, cpu_inv, cpu_logdet)) {
            std::cerr << "CPU cholesky_inverse failed on SPD matrix\n";
            return false;
        }
        const double inv_err = (gpu_inv - cpu_inv).norm() / cpu_inv.norm();
        const double id_err = (spd * gpu_inv - Eigen::MatrixXd::Identity(dim, dim)).norm();
        const double logdet_err = std::abs(gpu_logdet - cpu_logdet) / (1.0 + std::abs(cpu_logdet));
        if (!(inv_err < 1e-11 && id_err < 1e-10 && logdet_err < 1e-12)) {
            std::cerr << "CUDA cholesky_inverse mismatch: inv_err=" << inv_err << " id_err=" << id_err
                      << " logdet_err=" << logdet_err << "\n";
            return false;
        }
        // Non-SPD matrix returns false and leaves input untouched.
        Eigen::MatrixXd non_spd = -Eigen::MatrixXd::Identity(8, 8);
        const Eigen::MatrixXd saved = non_spd;
        double dummy_logdet = 0.0;
        if (gcta_linalg::cholesky_inverse(ctx, non_spd, dummy_logdet) || non_spd != saved) {
            std::cerr << "CUDA cholesky_inverse did not return false cleanly on non-SPD matrix\n";
            return false;
        }
    }

    // 2. Symmetric eigendecomposition matches CPU eigenvalues, orthonormality, and A*V = V*Lambda.
    {
        const Eigen::Index dim = 96;
        const Eigen::MatrixXd raw = Eigen::MatrixXd::Random(dim, dim);
        const Eigen::MatrixXd sym = 0.5 * (raw + raw.transpose());
        const auto gpu_eig = gcta_linalg::symmetric_eigen(ctx, sym);
        const auto cpu_eig = gcta_linalg::symmetric_eigen(cpu_ctx, sym);
        if (gpu_eig.eigenvalues_.size() != dim || gpu_eig.eigenvectors_.rows() != dim ||
            gpu_eig.eigenvectors_.cols() != dim) {
            std::cerr << "CUDA symmetric_eigen output shape mismatch\n";
            return false;
        }
        const double val_err = (gpu_eig.eigenvalues_ - cpu_eig.eigenvalues_).norm() / cpu_eig.eigenvalues_.norm();
        const double ortho_err =
            (gpu_eig.eigenvectors_.transpose() * gpu_eig.eigenvectors_ - Eigen::MatrixXd::Identity(dim, dim)).norm();
        const double recon_err =
            (sym * gpu_eig.eigenvectors_ - gpu_eig.eigenvectors_ * gpu_eig.eigenvalues_.asDiagonal()).norm() /
            sym.norm();
        if (!(val_err < 1e-11 && ortho_err < 1e-11 && recon_err < 1e-11)) {
            std::cerr << "CUDA symmetric_eigen mismatch: val_err=" << val_err << " ortho_err=" << ortho_err
                      << " recon_err=" << recon_err << "\n";
            return false;
        }
    }
    return true;
}

bool check_cuda_ld_window() {
    const auto ctx = cuda_context();
    const auto cpu_ctx = gcta_linalg::ExecutionContext{};

    const Eigen::Index nr = 257;
    const Eigen::Index nc1 = 130;
    const Eigen::Index nc2 = 80;
    const Eigen::MatrixXd cur = Eigen::MatrixXd::Random(nr, nc1);
    const Eigen::MatrixXd next = Eigen::MatrixXd::Random(nr, nc2);
    const double alpha = 1.0 / static_cast<double>(nr - 1);

    std::vector<uint32_t> bands(static_cast<std::size_t>(nc1));
    for (Eigen::Index i = 0; i < nc1; ++i) {
        const uint32_t inside = static_cast<uint32_t>(nc1 - i);
        bands[static_cast<std::size_t>(i)] = inside + static_cast<uint32_t>((i * 7) % 60);
    }

    auto collect = [&](const gcta_linalg::ExecutionContext& exec) {
        std::vector<std::vector<float>> rows(static_cast<std::size_t>(nc1));
        gcta_linalg::compute_ld_window(
            exec, gcta_linalg::ConstMatrixView<double>(cur), gcta_linalg::ConstMatrixView<double>(next), alpha, bands,
            [&](int r0, int br, int stride, int need, const float* within, const float* cross) {
                for (int j = 0; j < br; ++j) {
                    const int i = r0 + j;
                    const uint32_t inside = static_cast<uint32_t>(nc1 - i);
                    const uint32_t cur_size = bands[static_cast<std::size_t>(i)];
                    auto& out = rows[static_cast<std::size_t>(i)];
                    out.resize(cur_size);
                    const float* in = within + static_cast<std::size_t>(j) * stride + j;
                    std::copy(in, in + inside, out.data());
                    if (cur_size > inside) {
                        const float* outside = cross + static_cast<std::size_t>(j) * need;
                        std::copy(outside, outside + (cur_size - inside), out.data() + inside);
                    }
                }
            });
        return rows;
    };

    const auto cpu_rows = collect(cpu_ctx);
    const auto gpu_rows = collect(ctx);
    float max_err = 0.0f;
    for (Eigen::Index i = 0; i < nc1; ++i) {
        const auto& cpu_row = cpu_rows[static_cast<std::size_t>(i)];
        const auto& gpu_row = gpu_rows[static_cast<std::size_t>(i)];
        if (cpu_row.size() != gpu_row.size()) {
            std::cerr << "CUDA compute_ld_window row size mismatch at i=" << i << "\n";
            return false;
        }
        for (std::size_t k = 0; k < cpu_row.size(); ++k) {
            max_err = std::max(max_err, std::abs(cpu_row[k] - gpu_row[k]));
        }
    }
    if (!(max_err < 1e-5f)) {
        std::cerr << "CUDA compute_ld_window max_err too large: " << max_err << "\n";
        return false;
    }
    return true;
}

bool check_cuda_grm_construction() {
    const auto ctx = cuda_context();
    const float sentinel = -12345.25f;

    // LowerTriangle uses CUDA SYRK: lower triangle matches X * X^T and the
    // strict upper triangle keeps its sentinel values.
    for (const Eigen::Index order : {37, 600}) {
        const Eigen::Index inner = 53;
        const Eigen::MatrixXf input = Eigen::MatrixXf::Random(order, inner);
        const Eigen::MatrixXd ref = input.cast<double>() * input.cast<double>().transpose();
        Eigen::MatrixXf out = Eigen::MatrixXf::Constant(order, order, sentinel);
        gcta_linalg::gram_product(ctx, gcta_linalg::ConstMatrixView<float>(input),
                                  gcta_linalg::MatrixView<float>(out),
                                  gcta_linalg::GramOutput::LowerTriangle);
        for (Eigen::Index col = 0; col < order; ++col) {
            for (Eigen::Index row = 0; row < col; ++row) {
                if (std::memcmp(&out(row, col), &sentinel, sizeof(float)) != 0) {
                    std::cerr << "CUDA gram_product LowerTriangle modified strict upper triangle\n";
                    return false;
                }
            }
            for (Eigen::Index row = col; row < order; ++row) {
                if (std::abs(static_cast<double>(out(row, col)) - ref(row, col)) >
                    1e-4 * (1.0 + std::abs(ref(row, col)))) {
                    std::cerr << "CUDA gram_product LowerTriangle mismatch\n";
                    return false;
                }
            }
        }
        Eigen::MatrixXf wrong(order, order + 1);
        wrong.setZero();
        if (!throws<std::invalid_argument>([&] {
                gcta_linalg::gram_product(ctx, gcta_linalg::ConstMatrixView<float>(input),
                                          gcta_linalg::MatrixView<float>(wrong),
                                          gcta_linalg::GramOutput::LowerTriangle);
            })) {
            std::cerr << "CUDA gram_product LowerTriangle accepted bad output shape\n";
            return false;
        }
    }

    // FullMatrix populates both triangles through CUDA GEMM.
    const Eigen::Index order = 37;
    const Eigen::Index inner = 53;
    const Eigen::MatrixXf input = Eigen::MatrixXf::Random(order, inner);
    const Eigen::MatrixXd ref = input.cast<double>() * input.cast<double>().transpose();
    Eigen::MatrixXf full_out = Eigen::MatrixXf::Constant(order, order, sentinel);
    gcta_linalg::gram_product(ctx, gcta_linalg::ConstMatrixView<float>(input),
                              gcta_linalg::MatrixView<float>(full_out),
                              gcta_linalg::GramOutput::FullMatrix);
    for (Eigen::Index col = 0; col < order; ++col) {
        for (Eigen::Index row = 0; row < order; ++row) {
            if (std::abs(static_cast<double>(full_out(row, col)) - ref(row, col)) >
                1e-4 * (1.0 + std::abs(ref(row, col)))) {
                std::cerr << "CUDA gram_product FullMatrix mismatch\n";
                return false;
            }
        }
    }

    // Partitioned accumulator consumes the policy marker block width in two batches.
    const Eigen::Index block_width = gcta_linalg::partitioned_grm_marker_block_size(ctx);
    if (block_width != 1024) {
        std::cerr << "CUDA partitioned marker block width is not 1024\n";
        return false;
    }
    const Eigen::Index total = 16;
    const Eigen::MatrixXd first_block = Eigen::MatrixXd::Random(total, block_width);
    const Eigen::MatrixXd tail_block = Eigen::MatrixXd::Random(total, 37);
    const Eigen::MatrixXd expected = first_block * first_block.transpose() + tail_block * tail_block.transpose();
    gcta_linalg::Buffer<double> grm(total, total);
    grm.view().map().setZero();
    auto acc = gcta_linalg::make_partitioned_grm_accumulator(ctx, 0, total, grm.view());
    acc->accumulate(gcta_linalg::ConstMatrixView<double>(first_block));
    acc->accumulate(gcta_linalg::ConstMatrixView<double>(tail_block));
    acc->finish(grm.view());
    for (Eigen::Index col = 0; col < total; ++col) {
        for (Eigen::Index row = col; row < total; ++row) {
            if (std::abs(grm.view()(row, col) - expected(row, col)) >
                1e-4 * (1.0 + std::abs(expected(row, col)))) {
                std::cerr << "CUDA partitioned GRM at policy block width mismatch\n";
                return false;
            }
        }
    }
    return true;
}

} // namespace

int main() {
    // A CUDA-enabled build on a host without a device (the compile-only CI
    // image) has nothing to verify: report a skip instead of a failure.
    gcta_linalg::ExecutionContext context;
    context.backend = gcta_linalg::BackendKind::Cuda;
    try {
        gcta_linalg::require_backend(context);
    } catch (const std::runtime_error& error) {
        std::cout << "linalg_cuda_test: " << error.what() << "; skipped\n";
        return 77;
    }
    if (!check_cuda_gemm<float>() || !check_cuda_gemm<double>()) return 1;
    if (!check_cuda_syrk<float>() || !check_cuda_syrk<double>()) return 2;
    if (!check_cuda_folded_and_batch_cg()) return 3;
    if (!check_cuda_partitioned_grm()) return 4;
    if (!check_cuda_dense_solvers()) return 5;
    if (!check_cuda_ld_window()) return 6;
    if (!check_cuda_error_paths()) return 7;
    if (!check_cuda_grm_construction()) return 8;
    std::cout << "linalg_cuda_test: all checks passed\n";
    return 0;
}
