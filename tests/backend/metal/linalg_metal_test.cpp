// Apple Metal/MPS GPU backend operator suite for gcta::linalg.
// Validates FP32 GEMM (in-core and out-of-core tiled), SYRK (untiled and
// block-tiled, preserving upper-triangle sentinels), device-resident folded
// symmetric apply + BatchCG, double-buffered PartitionedGrmAccumulator,
// multi-strip compute_ld_window, concurrent multi-thread GEMM, FP64 loud
// rejections, and device/argument error paths.
// Returns 77 (CTest skip) when built on a host without an available Metal GPU.
#include "BackendHooks.h"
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
#include "backend/metal/metal_test_init.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

template <typename ExceptionType, typename Callable>
bool throws(Callable&& callable) {
    try {
        callable();
    } catch (const ExceptionType&) {
        return true;
    }
    return false;
}

// Deterministic working-set override for exercising the out-of-core GEMM tile
// loop and the multi-strip LD path; restores the prior environment on exit.
class MetalBudgetOverride {
  public:
    explicit MetalBudgetOverride(const char* value) {
        if (const char* existing = std::getenv("GCTA_METAL_BUDGET_BYTES")) {
            previous_ = existing;
            had_previous_ = true;
        }
        setenv("GCTA_METAL_BUDGET_BYTES", value, 1);
    }

    ~MetalBudgetOverride() {
        if (had_previous_) {
            setenv("GCTA_METAL_BUDGET_BYTES", previous_.c_str(), 1);
        } else {
            unsetenv("GCTA_METAL_BUDGET_BYTES");
        }
    }

    MetalBudgetOverride(const MetalBudgetOverride&) = delete;
    MetalBudgetOverride& operator=(const MetalBudgetOverride&) = delete;

  private:
    std::string previous_;
    bool had_previous_ = false;
};

float pattern_float(Eigen::Index row, Eigen::Index col) {
    return static_cast<float>(static_cast<double>((row * 31 + col * 17) % 101) / 101.0 - 0.5);
}

Eigen::MatrixXf make_pattern_float(Eigen::Index rows, Eigen::Index cols) {
    Eigen::MatrixXf mat(rows, cols);
    for (Eigen::Index col = 0; col < cols; ++col) {
        for (Eigen::Index row = 0; row < rows; ++row) {
            mat(row, col) = pattern_float(row, col);
        }
    }
    return mat;
}

bool check_metal_gemm(const gcta_linalg::ExecutionContext& ctx) {
    // All transpose combinations with padded strides and non-trivial alpha/beta.
    const Eigen::Index m_dim = 37;
    const Eigen::Index n_dim = 29;
    const Eigen::Index k_dim = 43;
    const Eigen::MatrixXf mat_a = make_pattern_float(m_dim, k_dim);
    const Eigen::MatrixXf mat_b = make_pattern_float(k_dim, n_dim);
    const Eigen::MatrixXf mat_c0 = make_pattern_float(m_dim, n_dim);

    for (const auto trans_a : {gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes}) {
        for (const auto trans_b : {gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes}) {
            const Eigen::MatrixXf stored_a = trans_a == gcta_linalg::Transpose::No ? mat_a : mat_a.transpose();
            const Eigen::MatrixXf stored_b = trans_b == gcta_linalg::Transpose::No ? mat_b : mat_b.transpose();

            // Padded storage (outer stride > rows) exercises strided pack/unpack.
            Eigen::MatrixXf pad_a = Eigen::MatrixXf::Constant(stored_a.rows() + 5, stored_a.cols(), -99.0f);
            pad_a.topRows(stored_a.rows()) = stored_a;
            Eigen::MatrixXf pad_b = Eigen::MatrixXf::Constant(stored_b.rows() + 3, stored_b.cols(), -99.0f);
            pad_b.topRows(stored_b.rows()) = stored_b;

            for (const float beta : {0.0f, 0.75f}) {
                const float alpha = 1.25f;
                Eigen::MatrixXf pad_c = Eigen::MatrixXf::Constant(m_dim + 7, n_dim, -77.0f);
                pad_c.topRows(m_dim) = mat_c0;
                const gcta_linalg::ConstMatrixView<float> lhs(pad_a.data(), stored_a.rows(), stored_a.cols(),
                                                              pad_a.outerStride());
                const gcta_linalg::ConstMatrixView<float> rhs(pad_b.data(), stored_b.rows(), stored_b.cols(),
                                                              pad_b.outerStride());
                gcta_linalg::MatrixView<float> out(pad_c.data(), m_dim, n_dim, pad_c.outerStride());
                gcta_linalg::gemm(ctx, lhs, rhs, out, trans_a, trans_b, alpha, beta);

                const Eigen::MatrixXd ref =
                    static_cast<double>(alpha) * (mat_a.cast<double>() * mat_b.cast<double>()) +
                    static_cast<double>(beta) * mat_c0.cast<double>();
                const double rel_err = (pad_c.topRows(m_dim).cast<double>() - ref).norm() / ref.norm();
                if (!(rel_err < 1e-5)) {
                    std::cerr << "Metal gemm mismatch: rel_err=" << rel_err << "\n";
                    return false;
                }
            }
        }
    }

    // Zero inner dimension beta-scaling and empty output no-op.
    Eigen::MatrixXf zero_k_out = mat_c0;
    gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(nullptr, m_dim, 0, m_dim),
                      gcta_linalg::ConstMatrixView<float>(nullptr, 0, n_dim, 0),
                      gcta_linalg::MatrixView<float>(zero_k_out), gcta_linalg::Transpose::No,
                      gcta_linalg::Transpose::No, 1.0f, 0.5f);
    if ((zero_k_out - 0.5f * mat_c0).norm() > 1e-6f) return false;

    gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(nullptr, m_dim, 0, m_dim),
                      gcta_linalg::ConstMatrixView<float>(nullptr, 0, n_dim, 0),
                      gcta_linalg::MatrixView<float>(zero_k_out), gcta_linalg::Transpose::No,
                      gcta_linalg::Transpose::No, 1.0f, 0.0f);
    if (zero_k_out.norm() != 0.0f) return false;

    Eigen::MatrixXf empty_out(0, 0);
    gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(nullptr, 0, 5, 0),
                      gcta_linalg::ConstMatrixView<float>(nullptr, 5, 0, 5),
                      gcta_linalg::MatrixView<float>(empty_out));

    // Geometry errors.
    Eigen::MatrixXf bad_out(m_dim, n_dim + 1);
    if (!throws<std::invalid_argument>([&] {
            gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(mat_a),
                              gcta_linalg::ConstMatrixView<float>(mat_a), gcta_linalg::MatrixView<float>(bad_out));
        })) {
        return false;
    }
    if (!throws<std::invalid_argument>([&] {
            gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(mat_a),
                              gcta_linalg::ConstMatrixView<float>(mat_b), gcta_linalg::MatrixView<float>(bad_out));
        })) {
        return false;
    }
    return true;
}

bool check_metal_syrk(const gcta_linalg::ExecutionContext& ctx) {
    const Eigen::Index order = 41;
    const Eigen::Index inner = 53;
    const Eigen::MatrixXf input = make_pattern_float(order, inner);
    const Eigen::MatrixXd ref_xx = input.cast<double>() * input.cast<double>().transpose();

    for (const float beta : {0.0f, 0.5f}) {
        const float alpha = 1.5f;
        Eigen::MatrixXf out = make_pattern_float(order, order);
        const Eigen::MatrixXf initial = out;
        // Fill strict upper triangle with sentinel bits that syrk_lower must preserve.
        const float sentinel = -12345.25f;
        for (Eigen::Index col = 0; col < order; ++col) {
            for (Eigen::Index row = 0; row < col; ++row) {
                out(row, col) = sentinel;
            }
        }
        gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(input), gcta_linalg::MatrixView<float>(out),
                                alpha, beta);

        for (Eigen::Index col = 0; col < order; ++col) {
            for (Eigen::Index row = 0; row < col; ++row) {
                if (std::memcmp(&out(row, col), &sentinel, sizeof(float)) != 0) {
                    std::cerr << "Metal syrk_lower modified strict upper triangle\n";
                    return false;
                }
            }
            for (Eigen::Index row = col; row < order; ++row) {
                const double expected =
                    static_cast<double>(alpha) * ref_xx(row, col) + static_cast<double>(beta) * initial(row, col);
                if (std::abs(static_cast<double>(out(row, col)) - expected) > 1e-4) {
                    std::cerr << "Metal syrk_lower value mismatch at (" << row << "," << col << ")\n";
                    return false;
                }
            }
        }
    }

    // Zero inner and zero order edge cases.
    Eigen::MatrixXf zero_k = Eigen::MatrixXf::Constant(order, order, 2.0f);
    gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(nullptr, order, 0, order),
                            gcta_linalg::MatrixView<float>(zero_k), 1.0f, 0.25f);
    if (std::abs(zero_k(order - 1, 0) - 0.5f) > 1e-6f || zero_k(0, order - 1) != 2.0f) return false;
    gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(nullptr, order, 0, order),
                            gcta_linalg::MatrixView<float>(zero_k), 1.0f, 0.0f);
    if (zero_k(order - 1, 0) != 0.0f || zero_k(0, order - 1) != 2.0f) return false;

    Eigen::MatrixXf empty_out(0, 0);
    gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(nullptr, 0, 5, 0),
                            gcta_linalg::MatrixView<float>(empty_out));

    Eigen::MatrixXf wrong(order, order + 1);
    if (!throws<std::invalid_argument>([&] {
            gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(input),
                                    gcta_linalg::MatrixView<float>(wrong));
        })) {
        return false;
    }
    return true;
}

bool check_metal_large_syrk(const gcta_linalg::ExecutionContext& ctx) {
    // order >= 512 selects the block-tiled lower-triangle path; the 600x600
    // shape leaves a partial 88-wide edge tile after two full 256 tiles.
    const Eigen::Index order = 600;
    const Eigen::Index inner = 64;
    const Eigen::MatrixXf input = make_pattern_float(order, inner);
    const Eigen::MatrixXd ref_xx = input.cast<double>() * input.cast<double>().transpose();

    for (const float beta : {0.0f, 0.5f}) {
        const float alpha = 1.5f;
        Eigen::MatrixXf out = make_pattern_float(order, order);
        const Eigen::MatrixXf initial = out;
        const float sentinel = -12345.25f;
        for (Eigen::Index col = 0; col < order; ++col) {
            for (Eigen::Index row = 0; row < col; ++row) {
                out(row, col) = sentinel;
            }
        }
        gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(input), gcta_linalg::MatrixView<float>(out),
                                alpha, beta);
        for (Eigen::Index col = 0; col < order; ++col) {
            for (Eigen::Index row = 0; row < col; ++row) {
                if (std::memcmp(&out(row, col), &sentinel, sizeof(float)) != 0) {
                    std::cerr << "Metal tiled syrk_lower modified strict upper triangle\n";
                    return false;
                }
            }
            for (Eigen::Index row = col; row < order; ++row) {
                const double expected =
                    static_cast<double>(alpha) * ref_xx(row, col) + static_cast<double>(beta) * initial(row, col);
                if (std::abs(static_cast<double>(out(row, col)) - expected) > 1e-4) {
                    std::cerr << "Metal tiled syrk_lower value mismatch at (" << row << "," << col << ")\n";
                    return false;
                }
            }
        }
    }
    return true;
}

bool check_metal_out_of_core_gemm(const gcta_linalg::ExecutionContext& ctx) {
    // A 16 KiB budget forces the tiled path across all transpose combinations
    // and both beta values.
    const Eigen::Index m_dim = 64;
    const Eigen::Index n_dim = 48;
    const Eigen::Index k_dim = 52;
    const Eigen::MatrixXf mat_a = make_pattern_float(m_dim, k_dim);
    const Eigen::MatrixXf mat_b = make_pattern_float(k_dim, n_dim);
    const Eigen::MatrixXf mat_c0 = make_pattern_float(m_dim, n_dim);
    {
        MetalBudgetOverride budget("16384");
        for (const auto trans_a : {gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes}) {
            for (const auto trans_b : {gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes}) {
                const Eigen::MatrixXf stored_a = trans_a == gcta_linalg::Transpose::No ? mat_a : mat_a.transpose();
                const Eigen::MatrixXf stored_b = trans_b == gcta_linalg::Transpose::No ? mat_b : mat_b.transpose();
                for (const float beta : {0.0f, 0.5f}) {
                    const float alpha = 1.25f;
                    Eigen::MatrixXf out = mat_c0;
                    const gcta_linalg::ConstMatrixView<float> lhs(stored_a.data(), stored_a.rows(), stored_a.cols(),
                                                                  stored_a.outerStride());
                    const gcta_linalg::ConstMatrixView<float> rhs(stored_b.data(), stored_b.rows(), stored_b.cols(),
                                                                  stored_b.outerStride());
                    gcta_linalg::MatrixView<float> out_view(out);
                    gcta_linalg::gemm(ctx, lhs, rhs, out_view, trans_a, trans_b, alpha, beta);

                    const Eigen::MatrixXd ref =
                        static_cast<double>(alpha) * (mat_a.cast<double>() * mat_b.cast<double>()) +
                        static_cast<double>(beta) * mat_c0.cast<double>();
                    const double rel_err = (out.cast<double>() - ref).norm() / ref.norm();
                    if (!(rel_err < 1e-5)) {
                        std::cerr << "Metal out-of-core gemm mismatch: rel_err=" << rel_err << "\n";
                        return false;
                    }
                }
            }
        }
    }

    // A budget too small for a 1x1 tile fails loudly instead of reading garbage.
    {
        MetalBudgetOverride budget("1");
        Eigen::MatrixXf tiny_lhs = make_pattern_float(4, 2);
        Eigen::MatrixXf tiny_rhs = make_pattern_float(2, 3);
        Eigen::MatrixXf tiny_out(4, 3);
        if (!throws<std::runtime_error>([&] {
                gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(tiny_lhs),
                                  gcta_linalg::ConstMatrixView<float>(tiny_rhs),
                                  gcta_linalg::MatrixView<float>(tiny_out));
            })) {
            return false;
        }
    }

    // Malformed or overflowing overrides must fail in the Metal operator instead
    // of wrapping (e.g. "-1") or falling back to a working budget.
    const Eigen::MatrixXf lhs = make_pattern_float(4, 2);
    const Eigen::MatrixXf rhs = make_pattern_float(2, 3);
    for (const char* budget_text : {"-1", "-16384", "", "   ", "0", "+1024", "16384junk", " 16384", "16384 ",
                                    "0x4000"}) {
        MetalBudgetOverride budget(budget_text);
        if (!throws<std::invalid_argument>([&] {
                Eigen::MatrixXf out(4, 3);
                gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(lhs),
                                  gcta_linalg::ConstMatrixView<float>(rhs),
                                  gcta_linalg::MatrixView<float>(out));
            })) {
            std::cerr << "Metal GEMM did not reject invalid budget override: '" << budget_text << "'\n";
            return false;
        }
    }
    for (const char* budget_text : {"18446744073709551616", "9999999999999999999999999999999999999999"}) {
        MetalBudgetOverride budget(budget_text);
        if (!throws<std::overflow_error>([&] {
                Eigen::MatrixXf out(4, 3);
                gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(lhs),
                                  gcta_linalg::ConstMatrixView<float>(rhs),
                                  gcta_linalg::MatrixView<float>(out));
            })) {
            std::cerr << "Metal GEMM did not reject overflowing budget override: '" << budget_text << "'\n";
            return false;
        }
    }
    return true;
}

bool check_metal_concurrent_gemm(const gcta_linalg::ExecutionContext& ctx) {
    // Concurrent host threads must each get their own command queue and scratch
    // buffers; the product itself is the same as the serial path.
    constexpr int THREAD_COUNT = 4;
    std::vector<int> thread_ok(static_cast<std::size_t>(THREAD_COUNT), 0);
    std::vector<std::thread> workers;
    workers.reserve(static_cast<std::size_t>(THREAD_COUNT));
    for (int idx = 0; idx < THREAD_COUNT; ++idx) {
        workers.emplace_back([&ctx, &thread_ok, idx] {
            const Eigen::Index m_dim = 24 + idx;
            const Eigen::Index n_dim = 19;
            const Eigen::Index k_dim = 21;
            const Eigen::MatrixXf lhs = make_pattern_float(m_dim, k_dim);
            const Eigen::MatrixXf rhs = make_pattern_float(k_dim, n_dim);
            Eigen::MatrixXf out = Eigen::MatrixXf::Zero(m_dim, n_dim);
            gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(lhs), gcta_linalg::ConstMatrixView<float>(rhs),
                              gcta_linalg::MatrixView<float>(out));
            const Eigen::MatrixXd ref = lhs.cast<double>() * rhs.cast<double>();
            const double rel_err = (out.cast<double>() - ref).norm() / ref.norm();
            thread_ok[static_cast<std::size_t>(idx)] = rel_err < 1e-5 ? 1 : 0;
        });
    }
    for (std::thread& worker : workers) {
        worker.join();
    }
    for (const int ok : thread_ok) {
        if (ok == 0) {
            std::cerr << "Metal concurrent gemm mismatch\n";
            return false;
        }
    }
    return true;
}

bool check_metal_folded_and_batch_cg(const gcta_linalg::ExecutionContext& ctx) {
    for (const int num_samples : {1, 2, 5, 13, 255, 257, 513}) {
        const int half = (num_samples + 1) / 2;
        Eigen::MatrixXf base = make_pattern_float(num_samples, num_samples);
        Eigen::MatrixXf dense = (base * base.transpose()) / static_cast<float>(num_samples);
        Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(half, half);
        Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(half, half);
        Eigen::VectorXf diag = dense.diagonal();
        for (int row = 0; row < num_samples; ++row) {
            for (int col = 0; col < row; ++col) {
                if (row < half) packed(row, col) = dense(row, col);
                else if (col < half) cross(row - half, col) = dense(row, col);
                else packed(col - half, row - half) = dense(row, col);
            }
        }
        const auto op = gcta_linalg::make_symmetric(ctx, std::move(packed), std::move(cross), std::move(diag));
        if (op->size() != num_samples) return false;

        const Eigen::MatrixXf rhs = make_pattern_float(num_samples, 7);
        const Eigen::MatrixXf prod = op->apply(ctx, rhs);
        const Eigen::MatrixXf prod_default = op->apply(rhs);
        const Eigen::MatrixXd ref = dense.cast<double>() * rhs.cast<double>();
        const double rel_err = (prod.cast<double>() - ref).norm() / std::max(1.0, ref.norm());
        if (!(rel_err < 3e-6) || (prod - prod_default).norm() > 1e-5f) {
            std::cerr << "Metal folded apply mismatch for n=" << num_samples << " err=" << rel_err << "\n";
            return false;
        }

        // Repeated width switches (including returning to a previously cached
        // width and repeating a width to hit the cache) must rebuild or reuse
        // the vector slabs correctly.
        for (const Eigen::Index width : {3, 7, 7, 3, 1, 3, 16, 5}) {
            const Eigen::MatrixXf width_rhs = make_pattern_float(num_samples, width);
            const Eigen::MatrixXf width_prod = op->apply(ctx, width_rhs);
            const Eigen::MatrixXd width_ref = dense.cast<double>() * width_rhs.cast<double>();
            const double width_err = (width_prod.cast<double>() - width_ref).norm() / std::max(1.0, width_ref.norm());
            if (!(width_err < 3e-6)) {
                std::cerr << "Metal folded width-switch apply mismatch for n=" << num_samples << " width=" << width
                          << " err=" << width_err << "\n";
                return false;
            }
        }

        if (num_samples == 5) {
            const Eigen::MatrixXf short_rhs = rhs.topRows(num_samples - 1);
            const Eigen::MatrixXf long_rhs = make_pattern_float(num_samples + 1, 7);
            const auto rejects_rhs = [&](const auto& candidate) {
                return throws<std::invalid_argument>([&] { (void)op->apply(candidate); }) &&
                       throws<std::invalid_argument>([&] { (void)op->apply(ctx, candidate); });
            };
            if (!rejects_rhs(short_rhs) || !rejects_rhs(long_rhs) || !rejects_rhs(2.0f * short_rhs) ||
                !rejects_rhs(2.0f * long_rhs)) {
                std::cerr << "Metal folded apply accepted an RHS row mismatch\n";
                return false;
            }
        }

        if (num_samples == 257) {
            const gcta_linalg::Shifted<float> shifted(*op, 2.0f);
            const auto sol = gcta_linalg::BatchCG::solve(shifted, rhs);
            const Eigen::MatrixXf residual = shifted.apply(ctx, sol) - rhs;
            if (!(residual.norm() / rhs.norm() < 1e-4f)) {
                std::cerr << "Metal BatchCG failed to converge for n=" << num_samples << "\n";
                return false;
            }

            // A different right-hand-side width must rebuild the cached vector
            // slabs and kernels; zero columns must skip them entirely.
            const Eigen::MatrixXf narrow_rhs = make_pattern_float(num_samples, 3);
            const Eigen::MatrixXf narrow_prod = op->apply(ctx, narrow_rhs);
            const Eigen::MatrixXd narrow_ref = dense.cast<double>() * narrow_rhs.cast<double>();
            const double narrow_err = (narrow_prod.cast<double>() - narrow_ref).norm() / narrow_ref.norm();
            if (!(narrow_err < 3e-6)) return false;
            const Eigen::MatrixXf empty_rhs(num_samples, 0);
            const Eigen::MatrixXf empty_prod = op->apply(ctx, empty_rhs);
            if (empty_prod.rows() != num_samples || empty_prod.cols() != 0) return false;
        }
    }

    // Empty and invalid folded constructions.
    const auto empty_op =
        gcta_linalg::make_symmetric(ctx, Eigen::MatrixXf(0, 0), Eigen::MatrixXf(0, 0), Eigen::VectorXf(0));
    if (empty_op->apply(ctx, Eigen::MatrixXf(0, 3)).rows() != 0) return false;
    if (!throws<std::invalid_argument>([&] {
            Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(2, 3);
            Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(2, 2);
            Eigen::VectorXf diag = Eigen::VectorXf::Ones(4);
            (void)gcta_linalg::make_symmetric(ctx, std::move(packed), std::move(cross), std::move(diag));
        })) {
        return false;
    }
    if (!throws<std::invalid_argument>([&] {
            Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(2, 2);
            Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(2, 2);
            Eigen::VectorXf diag = Eigen::VectorXf::Ones(1);
            (void)gcta_linalg::make_symmetric(ctx, std::move(packed), std::move(cross), std::move(diag));
        })) {
        return false;
    }
    if (!throws<std::invalid_argument>([&] {
            Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(3, 3);
            Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(1, 1);
            Eigen::VectorXf diag = Eigen::VectorXf::Ones(5);
            (void)gcta_linalg::make_symmetric(ctx, std::move(packed), std::move(cross), std::move(diag));
        })) {
        return false;
    }
    if (!throws<std::invalid_argument>([&] {
            Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(3, 3);
            Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(4, 3);
            Eigen::VectorXf diag = Eigen::VectorXf::Ones(5);
            (void)gcta_linalg::make_symmetric(ctx, std::move(packed), std::move(cross), std::move(diag));
        })) {
        std::cerr << "Metal folded construction accepted an oversized cross_block\n";
        return false;
    }
    return true;
}

bool check_metal_partitioned_grm(const gcta_linalg::ExecutionContext& ctx) {
    const Eigen::Index total = 23;
    // Six blocks alternate both pipeline slots and change the marker count each
    // time, forcing the cached MPS kernels and slot descriptors to be rebuilt.
    const std::vector<Eigen::Index> block_cols = {19, 17, 13, 5, 11, 7};
    std::vector<Eigen::MatrixXd> blocks;
    Eigen::MatrixXd expected = Eigen::MatrixXd::Zero(total, total);
    for (const Eigen::Index cols : block_cols) {
        blocks.push_back(make_pattern_float(total, cols).cast<double>());
        expected += blocks.back() * blocks.back().transpose();
    }

    auto verify_partition = [&](Eigen::Index part_first) {
        const Eigen::Index part_rows = total - part_first;
        gcta_linalg::Buffer<double> grm(part_rows, total);
        grm.view().map().setZero();
        auto acc = gcta_linalg::make_partitioned_grm_accumulator(ctx, part_first, part_rows, grm.view());
        for (const Eigen::MatrixXd& block : blocks) {
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(block));
        }
        acc->finish(grm.view());
        for (Eigen::Index row = 0; row < part_rows; ++row) {
            for (Eigen::Index col = 0; col <= part_first + row; ++col) {
                if (std::abs(grm.view()(row, col) - expected(part_first + row, col)) > 1e-4) {
                    std::cerr << "Metal partitioned GRM mismatch at partition " << part_first << " (" << row << ","
                              << col << ")\n";
                    return false;
                }
            }
        }
        return true;
    };
    if (!verify_partition(0) || !verify_partition(11)) return false;

    // Row count mismatch in accumulate and finish.
    {
        const Eigen::Index part_first = 11;
        const Eigen::Index part_rows = total - part_first;
        gcta_linalg::Buffer<double> grm(part_rows, total);
        auto acc = gcta_linalg::make_partitioned_grm_accumulator(ctx, part_first, part_rows, grm.view());
        if (!throws<std::invalid_argument>([&] {
                Eigen::MatrixXd wrong(total - 1, 3);
                acc->accumulate(gcta_linalg::ConstMatrixView<double>(wrong));
            })) {
            return false;
        }
        if (!throws<std::invalid_argument>([&] {
                gcta_linalg::Buffer<double> wrong(part_rows + 1, total);
                acc->finish(wrong.view());
            })) {
            return false;
        }
    }

    // Early destruction with a pending command buffer must wait for the GPU
    // before the accumulator's buffers are released.
    {
        gcta_linalg::Buffer<double> grm(total, total);
        grm.view().map().setZero();
        {
            auto pending_acc = gcta_linalg::make_partitioned_grm_accumulator(ctx, 0, total, grm.view());
            pending_acc->accumulate(gcta_linalg::ConstMatrixView<double>(blocks.front()));
        }
    }

    // Empty partition, budget rejection and FP64 loud rejection.
    {
        gcta_linalg::Buffer<double> empty_grm(0, 0);
        auto empty_acc = gcta_linalg::make_partitioned_grm_accumulator(ctx, 0, 0, empty_grm.view());
        empty_acc->accumulate(gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0));
        empty_acc->finish(empty_grm.view());
    }
    {
        MetalBudgetOverride budget("1024");
        gcta_linalg::Buffer<double> grm(total, total);
        if (!throws<std::runtime_error>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(ctx, 0, total, grm.view());
            })) {
            return false;
        }
    }
    {
        gcta_linalg::Buffer<double> grm(4, 4);
        if (!throws<std::runtime_error>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(ctx, 0, 4, grm.view(), true);
            })) {
            return false;
        }
    }
    return true;
}

bool check_metal_ld_window(const gcta_linalg::ExecutionContext& ctx) {
    const Eigen::Index num_samples = 64;
    const Eigen::Index nc1 = 80;
    const Eigen::Index nc2 = 40;
    const Eigen::MatrixXd cur = make_pattern_float(num_samples, nc1).cast<double>();
    const Eigen::MatrixXd nxt = make_pattern_float(num_samples, nc2).cast<double>();
    const double alpha = 1.0 / static_cast<double>(num_samples);
    std::vector<uint32_t> bands(static_cast<std::size_t>(nc1));
    for (Eigen::Index i = 0; i < nc1; ++i) {
        bands[static_cast<std::size_t>(i)] = static_cast<uint32_t>(i < 40 ? 25 : 65);
    }
    std::vector<uint32_t> wide_cross_bands(static_cast<std::size_t>(nc1));
    for (Eigen::Index i = 0; i < nc1; ++i) {
        // Forces need == max_next_need == 16, whose rowBytes is an exact float
        // multiple: the consumer receives the shared buffer without a copy.
        wide_cross_bands[static_cast<std::size_t>(i)] = static_cast<uint32_t>(i < 40 ? 25 : 56);
    }
    std::vector<uint32_t> small_bands(static_cast<std::size_t>(nc1), 25);
    const Eigen::MatrixXd narrow_next = make_pattern_float(num_samples, 16).cast<double>();
    const Eigen::MatrixXd empty_next(0, 0);

    // Reconstruct full lower-within and cross matrices from both CPU and Metal strips.
    auto collect = [&](const gcta_linalg::ExecutionContext& run_ctx, const Eigen::MatrixXd& cur_window,
                       const Eigen::MatrixXd& next_window, const std::vector<uint32_t>& band_values,
                       std::vector<int>* consumer_starts = nullptr) {
        std::vector<std::vector<float>> rows(static_cast<std::size_t>(cur_window.cols()));
        gcta_linalg::compute_ld_window(
            run_ctx, gcta_linalg::ConstMatrixView<double>(cur_window),
            gcta_linalg::ConstMatrixView<double>(next_window), alpha, band_values,
            [&](int row_start, int block_rows, int stride, int need, const float* within, const float* cross) {
                if (consumer_starts != nullptr) consumer_starts->push_back(row_start);
                for (int col = 0; col < block_rows; ++col) {
                    const int marker = row_start + col;
                    const uint32_t band = band_values[static_cast<std::size_t>(marker)];
                    const int inside_avail = stride - col;
                    const int inside_take = std::min<int>(static_cast<int>(band), inside_avail);
                    auto& dst = rows[static_cast<std::size_t>(marker)];
                    dst.clear();
                    const float* w_col = within + static_cast<std::size_t>(col) * static_cast<std::size_t>(stride) + col;
                    for (int k = 0; k < inside_take; ++k) dst.push_back(w_col[k]);
                    const int cross_take = std::min<int>(static_cast<int>(band) - inside_take, need);
                    if (cross_take > 0 && cross != nullptr) {
                        const float* c_col = cross + static_cast<std::size_t>(col) * static_cast<std::size_t>(need);
                        for (int k = 0; k < cross_take; ++k) dst.push_back(c_col[k]);
                    }
                }
            });
        return rows;
    };
    auto compare_rows = [](const std::vector<std::vector<float>>& cpu_rows,
                           const std::vector<std::vector<float>>& gpu_rows, double tolerance = 1e-5) {
        if (cpu_rows.size() != gpu_rows.size()) return false;
        for (std::size_t i = 0; i < cpu_rows.size(); ++i) {
            if (cpu_rows[i].size() != gpu_rows[i].size()) return false;
            for (std::size_t j = 0; j < cpu_rows[i].size(); ++j) {
                if (std::abs(cpu_rows[i][j] - gpu_rows[i][j]) > tolerance) {
                    std::cerr << "Metal compute_ld_window mismatch at (" << i << "," << j << ")\n";
                    return false;
                }
            }
        }
        return true;
    };

    if (!compare_rows(collect(gcta_linalg::ExecutionContext{}, cur, nxt, bands), collect(ctx, cur, nxt, bands))) {
        return false;
    }
    // Small and large budgets alter the strip width; the reconstructed matrix
    // must be identical and the two-slot pipeline must drain in order.
    {
        MetalBudgetOverride budget("16384");
        if (!compare_rows(collect(gcta_linalg::ExecutionContext{}, cur, nxt, bands), collect(ctx, cur, nxt, bands))) {
            return false;
        }
    }
    {
        MetalBudgetOverride budget("20000");
        if (!compare_rows(collect(gcta_linalg::ExecutionContext{}, cur, nxt, bands), collect(ctx, cur, nxt, bands))) {
            return false;
        }
    }
    // Non-aligned nc1 = 1023 forces serial-copy repacking whenever stride % 4 != 0;
    // narrow bands and a ~1 MiB budget select ~127-row strips whose early strips
    // exceed the 65536-element OpenMP threshold. Pin 1- vs 4-thread agreement and
    // ascending delivery order against the CPU oracle.
    {
        const Eigen::Index wide_samples = 128;
        const Eigen::Index wide_nc1 = 1023;
        const Eigen::Index wide_nc2 = 160;
        const Eigen::MatrixXd wide_cur = make_pattern_float(wide_samples, wide_nc1).cast<double>();
        const Eigen::MatrixXd wide_next = make_pattern_float(wide_samples, wide_nc2).cast<double>();
        std::vector<uint32_t> wide_bands(static_cast<std::size_t>(wide_nc1));
        for (Eigen::Index i = 0; i < wide_nc1; ++i) {
            const uint32_t inside = static_cast<uint32_t>(wide_nc1 - i);
            wide_bands[static_cast<std::size_t>(i)] = inside + 37U;
        }
        gcta_linalg::ExecutionContext single_thread_ctx = ctx;
        single_thread_ctx.num_threads = 1;
        gcta_linalg::ExecutionContext four_thread_ctx = ctx;
        four_thread_ctx.num_threads = 4;
        MetalBudgetOverride budget("1088512");
        std::vector<int> single_starts, four_starts;
        const auto single_rows = collect(single_thread_ctx, wide_cur, wide_next, wide_bands, &single_starts);
        const auto four_rows = collect(four_thread_ctx, wide_cur, wide_next, wide_bands, &four_starts);
        const auto cpu_rows = collect(gcta_linalg::ExecutionContext{}, wide_cur, wide_next, wide_bands);
        if (single_starts.size() < 2 || single_starts != four_starts || !std::is_sorted(single_starts.begin(), single_starts.end()) ||
            !compare_rows(cpu_rows, single_rows) || !compare_rows(cpu_rows, four_rows)) {
            std::cerr << "Metal non-aligned LD strip repack mismatch across thread counts\n";
            return false;
        }
    }
    // Exact cross rowBytes and max_next_need > 0.
    if (!compare_rows(collect(gcta_linalg::ExecutionContext{}, cur, narrow_next, wide_cross_bands),
                      collect(ctx, cur, narrow_next, wide_cross_bands))) {
        return false;
    }
    // No next-window need at all.
    if (!compare_rows(collect(gcta_linalg::ExecutionContext{}, cur, nxt, small_bands),
                      collect(ctx, cur, nxt, small_bands))) {
        return false;
    }
    // Absent next window.
    if (!compare_rows(collect(gcta_linalg::ExecutionContext{}, cur, empty_next, small_bands),
                      collect(ctx, cur, empty_next, small_bands))) {
        return false;
    }

    // A consumer exception must drain the other in-flight strip before its
    // shared cross buffer can be observed or reused by a same-thread retry.
    {
        constexpr Eigen::Index exception_samples = 16384;
        constexpr Eigen::Index exception_markers = 1536;
        constexpr int exception_next_count = 16;
        constexpr int active_row_start = 512;
        const Eigen::MatrixXd warm_cur = Eigen::MatrixXd::Zero(exception_samples, exception_markers);
        const Eigen::MatrixXd warm_next = Eigen::MatrixXd::Zero(exception_samples, exception_next_count);
        const Eigen::MatrixXd actual_cur = make_pattern_float(exception_samples, exception_markers).cast<double>();
        const Eigen::MatrixXd actual_next = make_pattern_float(exception_samples, exception_next_count).cast<double>();
        std::vector<uint32_t> exception_bands(static_cast<std::size_t>(exception_markers));
        for (Eigen::Index row = 0; row < exception_markers; ++row) {
            exception_bands[static_cast<std::size_t>(row)] =
                static_cast<uint32_t>(exception_markers - row + exception_next_count);
        }

        // 1536 * 4 + 16 * 4 = 6208 bytes per strip row; this budget
        // selects three 512-row strips and a direct 16-column cross buffer.
        MetalBudgetOverride budget("6356992");
        const float* active_cross = nullptr;
        bool active_shape = false;
        gcta_linalg::compute_ld_window(
            ctx, gcta_linalg::ConstMatrixView<double>(warm_cur), gcta_linalg::ConstMatrixView<double>(warm_next),
            alpha, exception_bands,
            [&](int row_start, int block_rows, int, int need, const float*, const float* cross) {
                if (row_start == active_row_start) {
                    active_shape = block_rows == 512 && need == exception_next_count && cross != nullptr;
                    active_cross = cross;
                }
            });
        if (!active_shape) {
            std::cerr << "Metal LD exception setup did not select the direct second strip\n";
            return false;
        }

        struct ExpectedConsumerError {};
        int consumer_calls = 0;
        int first_row_start = -1;
        bool expected_error = false;
        try {
            gcta_linalg::compute_ld_window(
                ctx, gcta_linalg::ConstMatrixView<double>(actual_cur),
                gcta_linalg::ConstMatrixView<double>(actual_next), alpha, exception_bands,
                [&](int row_start, int, int, int, const float*, const float*) {
                    ++consumer_calls;
                    first_row_start = row_start;
                    throw ExpectedConsumerError{};
                });
        } catch (const ExpectedConsumerError&) {
            expected_error = true;
        } catch (...) {
            std::cerr << "Metal LD consumer exception changed type during cleanup\n";
            return false;
        }
        if (!expected_error || consumer_calls != 1 || first_row_start != 0) {
            std::cerr << "Metal LD consumer exception did not reach the first delivered strip\n";
            return false;
        }

        // The second slot was submitted but not delivered when slot zero's
        // consumer threw. Its cross values must already match an independent
        // host dot-product oracle when the exception reaches the caller.
        for (int col = 0; col < 512; ++col) {
            for (int next_col = 0; next_col < exception_next_count; ++next_col) {
                const double expected =
                    alpha * actual_next.col(next_col).dot(actual_cur.col(active_row_start + col));
                const float actual = active_cross[static_cast<std::size_t>(col) * exception_next_count + next_col];
                if (std::abs(static_cast<double>(actual) - expected) > 5e-3) {
                    std::cerr << "Metal LD exception returned with an unfinished second strip at (" << col << ","
                              << next_col << "): actual=" << actual << " expected=" << expected << "\n";
                    return false;
                }
            }
        }

        std::vector<int> consumer_starts;
        const auto gpu_rows = collect(ctx, actual_cur, actual_next, exception_bands, &consumer_starts);
        const auto cpu_rows = collect(gcta_linalg::ExecutionContext{}, actual_cur, actual_next, exception_bands);
        const std::vector<int> expected_starts{0, 512, 1024};
        if (consumer_starts != expected_starts || !compare_rows(cpu_rows, gpu_rows, 5e-3)) {
            std::cerr << "Metal LD same-thread retry after consumer exception mismatched\n";
            return false;
        }
    }

    // Empty current window invokes no callback.
    bool invoked = false;
    gcta_linalg::compute_ld_window(
        ctx, gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0),
        gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0), 1.0, {},
        [&](int, int, int, int, const float*, const float*) { invoked = true; });
    return !invoked;
}

// Metal LD is a real FP32 GPU operator (double inputs are cast to float on
// upload, not an FP64-only operator), so oversized 64-bit rows/cols must fail
// with std::overflow_error on this path rather than an FP64 rejection or silent
// narrowing. Fake pointers live in unmapped page zero so any dereference faults.
bool check_metal_ld_index_overflow(const gcta_linalg::ExecutionContext& ctx) {
    const Eigen::Index limit_plus_one = static_cast<Eigen::Index>(std::numeric_limits<int>::max()) + 1;
    const Eigen::Index wrap_to_zero = static_cast<Eigen::Index>(1) << 32;
    const double* fake_ptr = reinterpret_cast<const double*>(static_cast<uintptr_t>(1));
    const gcta_linalg::ConstMatrixView<double> empty_next(nullptr, 0, 0, 0);
    bool ok = true;

    for (const Eigen::Index huge_rows : {limit_plus_one, wrap_to_zero}) {
        const gcta_linalg::ConstMatrixView<double> current(fake_ptr, huge_rows, 1, huge_rows);
        int consumer_calls = 0;
        if (!throws<std::overflow_error>([&] {
                gcta_linalg::compute_ld_window(ctx, current, empty_next, 1.0, {1},
                                               [&](int, int, int, int, const float*, const float*) {
                                                   ++consumer_calls;
                                               });
            }) ||
            consumer_calls != 0) {
            std::cerr << "Metal compute_ld_window accepted current.rows=" << huge_rows << '\n';
            ok = false;
        }
    }

    // current.cols beyond band_sizes' non-allocating extent is driven through
    // the backend hook directly on the same real Metal float LD path.
    for (const Eigen::Index huge_cols : {limit_plus_one, wrap_to_zero}) {
        const gcta_linalg::ConstMatrixView<double> current(fake_ptr, 4, huge_cols, 4);
        int consumer_calls = 0;
        if (!throws<std::overflow_error>([&] {
                gcta_linalg::metal::compute_ld_window(
                    ctx, current, empty_next, 1.0, {1},
                    [&](int, int, int, int, const float*, const float*) { ++consumer_calls; });
            }) ||
            consumer_calls != 0) {
            std::cerr << "metal::compute_ld_window accepted current.cols=" << huge_cols << '\n';
            ok = false;
        }
    }

    // next.cols overflow on the real Metal LD path must fail before any strip
    // is emitted (old code narrowed num_next negative and ignored next).
    const Eigen::MatrixXd current_real = make_pattern_float(4, 2).cast<double>();
    for (const Eigen::Index huge_next_cols : {limit_plus_one, wrap_to_zero}) {
        const gcta_linalg::ConstMatrixView<double> huge_next(fake_ptr, 4, huge_next_cols, 4);
        int consumer_calls = 0;
        if (!throws<std::overflow_error>([&] {
                gcta_linalg::compute_ld_window(ctx, gcta_linalg::ConstMatrixView<double>(current_real), huge_next, 1.0,
                                               {6, 6}, [&](int, int, int, int, const float*, const float*) {
                                                   ++consumer_calls;
                                               });
            }) ||
            consumer_calls != 0) {
            std::cerr << "Metal compute_ld_window accepted next.cols=" << huge_next_cols << '\n';
            ok = false;
        }
    }

    // Legal INT_MAX row boundary with zero columns stays a no-op on Metal LD.
    {
        int consumer_calls = 0;
        gcta_linalg::compute_ld_window(ctx,
                                       gcta_linalg::ConstMatrixView<double>(nullptr, std::numeric_limits<int>::max(), 0,
                                                                            std::numeric_limits<int>::max()),
                                       empty_next, 1.0, {},
                                       [&](int, int, int, int, const float*, const float*) { ++consumer_calls; });
        if (consumer_calls != 0) {
            std::cerr << "Metal compute_ld_window emitted strips for zero-column INT_MAX-row window\n";
            ok = false;
        }
    }
    return ok;
}

bool check_metal_fp64_and_error_paths(const gcta_linalg::ExecutionContext& ctx) {
    gcta_linalg::Buffer<float> a_f(4, 4);
    gcta_linalg::Buffer<float> b_f(4, 4);
    gcta_linalg::Buffer<float> c_f(4, 4);
    a_f.view().map().setIdentity();
    b_f.view().map().setIdentity();
    c_f.view().map().setZero();
    gcta_linalg::Buffer<double> a_d(4, 4);
    gcta_linalg::Buffer<double> b_d(4, 4);
    gcta_linalg::Buffer<double> c_d(4, 4);
    a_d.view().map().setIdentity();
    b_d.view().map().setIdentity();
    c_d.view().map().setZero();
    double logdet = 0.0;
    Eigen::MatrixXd spd = Eigen::MatrixXd::Identity(4, 4);

    const bool fp64_rejected =
        throws<std::runtime_error>([&] {
            gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<double>(a_d.view()),
                              gcta_linalg::ConstMatrixView<double>(b_d.view()), c_d.view());
        }) &&
        throws<std::runtime_error>([&] {
            gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<double>(a_d.view()), c_d.view());
        }) &&
        throws<std::runtime_error>([&] {
            Eigen::MatrixXd packed = Eigen::MatrixXd::Zero(2, 2);
            Eigen::MatrixXd cross = Eigen::MatrixXd::Zero(2, 2);
            Eigen::VectorXd diag = Eigen::VectorXd::Ones(4);
            (void)gcta_linalg::make_symmetric(ctx, std::move(packed), std::move(cross), std::move(diag));
        }) &&
        throws<std::runtime_error>([&] { (void)gcta_linalg::cholesky_inverse(ctx, spd, logdet); }) &&
        throws<std::runtime_error>([&] { (void)gcta_linalg::symmetric_eigen(ctx, spd); });
    if (!fp64_rejected) return false;

    gcta_linalg::ExecutionContext bad_threads = ctx;
    bad_threads.num_threads = -1;
    gcta_linalg::ExecutionContext neg_device = ctx;
    neg_device.device_id = -1;
    gcta_linalg::ExecutionContext oob_device = ctx;
    oob_device.device_id = 999;

    // Context errors precede both FP32 backend work and FP64 unsupported-type
    // rejections on the real Metal backend.
    const auto rejects_with_invalid_argument = [&](const gcta_linalg::ExecutionContext& bad_ctx) {
        return throws<std::invalid_argument>([&] {
                   gcta_linalg::gemm(bad_ctx, gcta_linalg::ConstMatrixView<float>(a_f.view()),
                                     gcta_linalg::ConstMatrixView<float>(b_f.view()), c_f.view());
               }) &&
               throws<std::invalid_argument>([&] {
                   gcta_linalg::gemm(bad_ctx, gcta_linalg::ConstMatrixView<double>(a_d.view()),
                                     gcta_linalg::ConstMatrixView<double>(b_d.view()), c_d.view());
               }) &&
               throws<std::invalid_argument>([&] {
                   gcta_linalg::syrk_lower(bad_ctx, gcta_linalg::ConstMatrixView<float>(a_f.view()), c_f.view());
               }) &&
               throws<std::invalid_argument>([&] {
                   gcta_linalg::syrk_lower(bad_ctx, gcta_linalg::ConstMatrixView<double>(a_d.view()), c_d.view());
               });
    };
    gcta_linalg::ExecutionContext both_bad = bad_threads;
    both_bad.device_id = -1;
    if (!rejects_with_invalid_argument(bad_threads) || !rejects_with_invalid_argument(neg_device) ||
        !rejects_with_invalid_argument(both_bad)) {
        std::cerr << "Metal gemm/syrk_lower context errors did not take priority in FP32/FP64\n";
        return false;
    }

    return !gcta_linalg::device_name(ctx).empty() &&
           throws<std::invalid_argument>([&] { gcta_linalg::require_backend(bad_threads); }) &&
           throws<std::invalid_argument>([&] { gcta_linalg::require_backend(neg_device); }) &&
           throws<std::invalid_argument>([&] { gcta_linalg::require_backend(oob_device); }) &&
           throws<std::invalid_argument>([&] { (void)gcta_linalg::device_name(neg_device); }) &&
           throws<std::invalid_argument>([&] { (void)gcta_linalg::device_name(oob_device); });
}

bool check_metal_budget_accounting(const gcta_linalg::ExecutionContext& ctx) {
    // SYRK stages input and full output without tiling its storage. order = 1024
    // has rowBytes 4096, so input and output are exactly 4 MiB each.
    {
        const Eigen::Index order = 1024;
        const Eigen::MatrixXf input = make_pattern_float(order, order);
        const Eigen::MatrixXf initial = make_pattern_float(order, order);
        Eigen::MatrixXf output = initial;
        const float sentinel = -12345.25f;
        for (Eigen::Index col = 0; col < order; ++col) {
            for (Eigen::Index row = 0; row < col; ++row) output(row, col) = sentinel;
        }
        const Eigen::MatrixXf before_call = output;
        const Eigen::MatrixXd ref_xx = input.cast<double>() * input.cast<double>().transpose();

        {
            MetalBudgetOverride budget("8388608");
            gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(input),
                                    gcta_linalg::MatrixView<float>(output), 1.0f, 0.5f);
        }
        for (Eigen::Index col = 0; col < order; col += 7) {
            for (Eigen::Index row = col; row < order; row += 11) {
                const double expected =
                    ref_xx(row, col) + 0.5 * static_cast<double>(initial(row, col));
                if (std::abs(static_cast<double>(output(row, col)) - expected) > 1e-3) {
                    std::cerr << "Metal syrk_lower exact-fit budget numeric mismatch\n";
                    return false;
                }
            }
            for (Eigen::Index row = 0; row < col; row += 13) {
                if (std::memcmp(&output(row, col), &sentinel, sizeof(float)) != 0) {
                    std::cerr << "Metal syrk_lower exact-fit budget modified strict upper triangle\n";
                    return false;
                }
            }
        }

        output = before_call;
        {
            MetalBudgetOverride budget("8388607");
            if (!throws<std::runtime_error>([&] {
                    gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(input),
                                            gcta_linalg::MatrixView<float>(output), 1.0f, 0.5f);
                })) {
                std::cerr << "Metal syrk_lower did not reject input+output above working-set budget\n";
                return false;
            }
        }
        if (std::memcmp(output.data(), before_call.data(),
                        static_cast<std::size_t>(order * order) * sizeof(float)) != 0) {
            std::cerr << "Metal syrk_lower budget rejection modified caller output\n";
            return false;
        }

        const Eigen::MatrixXf tall_input = make_pattern_float(2048, 1024);
        Eigen::MatrixXf tall_output(2048, 2048);
        {
            MetalBudgetOverride budget("16777216");
            if (!throws<std::runtime_error>([&] {
                    gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(tall_input),
                                            gcta_linalg::MatrixView<float>(tall_output));
                })) {
                std::cerr << "Metal syrk_lower did not reject 24 MiB staging on a 16 MiB budget\n";
                return false;
            }
        }

        const Eigen::MatrixXf tiny_input = make_pattern_float(64, 32);
        Eigen::MatrixXf tiny_output(64, 64);
        for (const char* budget_text : {"-1", "0", "1024abc"}) {
            MetalBudgetOverride budget(budget_text);
            if (!throws<std::invalid_argument>([&] {
                    gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(tiny_input),
                                            gcta_linalg::MatrixView<float>(tiny_output));
                })) {
                std::cerr << "Metal syrk_lower did not reject invalid budget: " << budget_text << '\n';
                return false;
            }
        }
        {
            MetalBudgetOverride budget("18446744073709551616");
            if (!throws<std::overflow_error>([&] {
                    gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(tiny_input),
                                            gcta_linalg::MatrixView<float>(tiny_output));
                })) {
                std::cerr << "Metal syrk_lower did not reject overflowing budget\n";
                return false;
            }
        }
    }

    // Partitioned GRM constructor checks grm_buf_ alone. part_first = 2000,
    // part_rows = 500 (rowBytes 8000 and 2000) gives grm_bytes = 5,000,000 bytes.
    // A 1024-marker block needs 2 * 1024 * 2000 + 2 * 1024 * 8000 = 20,480,000
    // staging bytes on top of grm_buf_ (25,480,000 total) > 10,000,000 budget,
    // while 48-80 marker blocks need at most 6,600,000 total. A rejected large
    // block must leave the accumulator unchanged so smaller blocks still run.
    {
        const Eigen::Index part_first = 2000;
        const Eigen::Index part_rows = 500;
        const Eigen::Index total = part_first + part_rows;
        const Eigen::MatrixXd big_block = make_pattern_float(total, 1024).cast<double>();
        const std::vector<Eigen::MatrixXd> small_blocks = {
            make_pattern_float(total, 64).cast<double>(),
            make_pattern_float(total, 80).cast<double>(),
            make_pattern_float(total, 48).cast<double>(),
        };
        Eigen::MatrixXd grm = Eigen::MatrixXd::Zero(part_rows, total);
        gcta_linalg::MatrixView<double> grm_view(grm);
        {
            MetalBudgetOverride budget("10000000");
            auto acc = gcta_linalg::make_partitioned_grm_accumulator(ctx, part_first, part_rows, grm_view);
            const Eigen::MatrixXd grm_before_reject = grm;
            if (!throws<std::runtime_error>([&] {
                    acc->accumulate(gcta_linalg::ConstMatrixView<double>(big_block));
                })) {
                std::cerr << "Metal partitioned accumulate did not reject staging above budget\n";
                return false;
            }
            if (grm != grm_before_reject) {
                std::cerr << "Metal partitioned budget rejection wrote host GRM\n";
                return false;
            }
            for (const Eigen::MatrixXd& block : small_blocks) {
                acc->accumulate(gcta_linalg::ConstMatrixView<double>(block));
            }
            acc->finish(grm_view);

            Eigen::MatrixXd expected = Eigen::MatrixXd::Zero(part_rows, total);
            for (const Eigen::MatrixXd& block : small_blocks) {
                expected.noalias() += block.bottomRows(part_rows) * block.transpose();
            }
            const double rel_err = (grm - expected).norm() / expected.norm();
            if (!(rel_err < 1e-4)) {
                std::cerr << "Metal partitioned recovery after budget rejection mismatch: rel_err=" << rel_err << '\n';
                return false;
            }
        }

        // Invalid budget overrides are validated by accumulate() and also leave
        // the accumulator reusable on the next call.
        const Eigen::Index small_total = 256;
        Eigen::MatrixXd small_grm = Eigen::MatrixXd::Zero(small_total, small_total);
        {
            gcta_linalg::MatrixView<double> small_grm_view(small_grm);
            auto acc = gcta_linalg::make_partitioned_grm_accumulator(ctx, 0, small_total, small_grm_view);
            const Eigen::MatrixXd valid_block = make_pattern_float(small_total, 16).cast<double>();
            {
                MetalBudgetOverride budget("-1");
                if (!throws<std::invalid_argument>([&] {
                        acc->accumulate(gcta_linalg::ConstMatrixView<double>(valid_block));
                    })) {
                    std::cerr << "Metal partitioned accumulate did not reject invalid budget override\n";
                    return false;
                }
            }
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(valid_block));
            acc->finish(small_grm_view);
        }
        const Eigen::MatrixXd expected_small = make_pattern_float(small_total, 16).cast<double>();
        const Eigen::MatrixXd ref_small = expected_small * expected_small.transpose();
        if ((small_grm - ref_small).norm() / ref_small.norm() > 1e-4) {
            std::cerr << "Metal partitioned result after invalid budget rejection mismatch\n";
            return false;
        }
    }
    return true;
}

bool check_metal_gram_product(const gcta_linalg::ExecutionContext& ctx) {
    // LowerTriangle must use SYRK on Metal: lower entries match X * X^T while
    // strict-upper sentinels stay untouched, across untiled and tiled orders.
    const float sentinel = -12345.25f;
    for (const Eigen::Index order : {41, 600}) {
        const Eigen::Index inner = 53;
        const Eigen::MatrixXf input = make_pattern_float(order, inner);
        Eigen::MatrixXf padded_input = Eigen::MatrixXf::Constant(input.rows() + 4, inner, -88.0f);
        padded_input.topRows(order) = input;
        const Eigen::MatrixXd ref_xx = input.cast<double>() * input.cast<double>().transpose();

        Eigen::MatrixXf padded_out = Eigen::MatrixXf::Constant(order + 7, order, -99.0f);
        padded_out.topRows(order).setConstant(sentinel);
        gcta_linalg::gram_product(ctx,
                                  gcta_linalg::ConstMatrixView<float>(padded_input.data(), order, inner,
                                                                      padded_input.outerStride()),
                                  gcta_linalg::MatrixView<float>(padded_out.data(), order, order,
                                                                 padded_out.outerStride()),
                                  gcta_linalg::GramOutput::LowerTriangle);

        for (Eigen::Index col = 0; col < order; ++col) {
            for (Eigen::Index row = 0; row < col; ++row) {
                if (std::memcmp(&padded_out(row, col), &sentinel, sizeof(float)) != 0) {
                    std::cerr << "Metal gram_product LowerTriangle wrote strict upper triangle\n";
                    return false;
                }
            }
            for (Eigen::Index row = col; row < order; ++row) {
                if (std::abs(static_cast<double>(padded_out(row, col)) - ref_xx(row, col)) > 1e-4) {
                    std::cerr << "Metal gram_product LowerTriangle mismatch at (" << row << "," << col << ")\n";
                    return false;
                }
            }
            for (Eigen::Index row = order; row < order + 7; ++row) {
                if (padded_out(row, col) != -99.0f) {
                    std::cerr << "Metal gram_product LowerTriangle wrote past outer stride\n";
                    return false;
                }
            }
        }

        Eigen::MatrixXf wrong_shape(order, order + 1);
        wrong_shape.setZero();
        if (!throws<std::invalid_argument>([&] {
                gcta_linalg::gram_product(ctx, gcta_linalg::ConstMatrixView<float>(input),
                                          gcta_linalg::MatrixView<float>(wrong_shape),
                                          gcta_linalg::GramOutput::LowerTriangle);
            })) {
            std::cerr << "Metal gram_product LowerTriangle accepted bad output shape\n";
            return false;
        }
    }

    // FullMatrix must populate both triangles on Metal (full GEMM, not SYRK),
    // even for the non-square product geometry of a shrunk keep_ subset.
    const Eigen::Index order = 37;
    const Eigen::Index inner = 53;
    const Eigen::MatrixXf input = make_pattern_float(order, inner);
    const Eigen::MatrixXd ref_xx = input.cast<double>() * input.cast<double>().transpose();
    Eigen::MatrixXf full_out = Eigen::MatrixXf::Constant(order, order, sentinel);
    gcta_linalg::gram_product(ctx, gcta_linalg::ConstMatrixView<float>(input),
                              gcta_linalg::MatrixView<float>(full_out), gcta_linalg::GramOutput::FullMatrix);
    for (Eigen::Index col = 0; col < order; ++col) {
        for (Eigen::Index row = 0; row < order; ++row) {
            if (std::abs(static_cast<double>(full_out(row, col)) - ref_xx(row, col)) > 1e-4) {
                std::cerr << "Metal gram_product FullMatrix mismatch at (" << row << "," << col << ")\n";
                return false;
            }
        }
    }
    Eigen::MatrixXf wrong_full(order, order + 1);
    wrong_full.setZero();
    if (!throws<std::invalid_argument>([&] {
            gcta_linalg::gram_product(ctx, gcta_linalg::ConstMatrixView<float>(input),
                                      gcta_linalg::MatrixView<float>(wrong_full),
                                      gcta_linalg::GramOutput::FullMatrix);
        })) {
        std::cerr << "Metal gram_product FullMatrix accepted bad output shape\n";
        return false;
    }
    return true;
}

bool check_metal_partitioned_block_policy(const gcta_linalg::ExecutionContext& ctx) {
    const Eigen::Index block_width = gcta_linalg::partitioned_grm_marker_block_size(ctx);
    if (block_width != 1024) {
        std::cerr << "Metal partitioned marker block width is not 1024\n";
        return false;
    }
    const Eigen::Index total = 16;
    const Eigen::MatrixXd first_block = make_pattern_float(total, block_width).cast<double>();
    const Eigen::MatrixXd tail_block = make_pattern_float(total, 37).cast<double>();
    const Eigen::MatrixXd expected = first_block * first_block.transpose() +
                                     tail_block * tail_block.transpose();

    for (const Eigen::Index part_first : {Eigen::Index{0}, Eigen::Index{5}}) {
        const Eigen::Index part_rows = total - part_first;
        gcta_linalg::Buffer<double> grm(part_rows, total);
        grm.view().map().setZero();
        auto acc = gcta_linalg::make_partitioned_grm_accumulator(ctx, part_first, part_rows, grm.view());
        acc->accumulate(gcta_linalg::ConstMatrixView<double>(first_block));
        acc->accumulate(gcta_linalg::ConstMatrixView<double>(tail_block));
        acc->finish(grm.view());
        for (Eigen::Index row = 0; row < part_rows; ++row) {
            for (Eigen::Index col = 0; col <= part_first + row; ++col) {
                const double expected_value = expected(part_first + row, col);
                const double tolerance = 2e-4 * std::max(1.0, std::abs(expected_value));
                if (std::abs(grm.view()(row, col) - expected_value) > tolerance) {
                    std::cerr << "Metal partitioned GRM at policy block width mismatch at (" << row << ","
                              << col << ")\n";
                    return false;
                }
            }
        }
    }
    return true;
}

} // namespace

int main() {
    gcta_linalg::ExecutionContext ctx;
    ctx.backend = gcta_linalg::BackendKind::Metal;
    ctx.device_id = 0;
    if (const int init_exit_code = metal_test::require_metal_ctest_backend(ctx)) return init_exit_code;

    if (!check_metal_gemm(ctx)) return 1;
    if (!check_metal_syrk(ctx)) return 2;
    if (!check_metal_large_syrk(ctx)) return 3;
    if (!check_metal_folded_and_batch_cg(ctx)) return 4;
    if (!check_metal_partitioned_grm(ctx)) return 5;
    if (!check_metal_ld_window(ctx)) return 6;
    if (!check_metal_out_of_core_gemm(ctx)) return 7;
    if (!check_metal_concurrent_gemm(ctx)) return 8;
    if (!check_metal_fp64_and_error_paths(ctx)) return 9;
    if (!check_metal_ld_index_overflow(ctx)) return 10;
    if (!check_metal_budget_accounting(ctx)) return 11;
    if (!check_metal_gram_product(ctx)) return 12;
    if (!check_metal_partitioned_block_policy(ctx)) return 13;

    std::cout << "linalg_metal_test: all checks passed\n";
    return 0;
}
