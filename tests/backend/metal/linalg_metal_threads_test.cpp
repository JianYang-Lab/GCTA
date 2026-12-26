// Real Metal regression for ExecutionContext::num_threads on Metal host OpenMP
// loops. Uses a test-only libomp interposition library (metal_omp_probe.cpp,
// linked as gcta_test_metal_omp_probe) to observe the actual team size inside
// every OpenMP loop executed by Metal host pack/unpack/cast/scatter/materialize
// helpers — no production hooks or environment variables. CTest runs this
// binary with ambient OMP_NUM_THREADS=4 and BLAS pinned to one thread so that
// positive context.num_threads (exactly that many threads) and 0 (the
// omp_get_max_threads default of 4) are distinguishable, and so that the old
// implementation (which omitted num_threads on Metal pragmas and dropped
// construction/call contexts) fails by running 4-thread teams for 1-thread
// contexts. Returns 77 (CTest skip) when no Metal GPU is available.

#include "linalg/Buffer.hpp"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "linalg/LdWindow.h"
#include "linalg/MakeSymmetric.h"
#include "linalg/PartitionedGrmAccumulator.h"
#include "linalg/SymmetricOperator.hpp"
#include "linalg/Syrk.h"

#include <Eigen/Dense>
#include <omp.h>

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// Exported by gcta_test_metal_omp_probe.
extern "C" void metal_omp_probe_begin();
extern "C" void metal_omp_probe_end();
extern "C" const int* metal_omp_probe_teams(std::size_t* count);

namespace {

class ProbeSession {
  public:
    ProbeSession() {
        metal_omp_probe_begin();
    }
    ~ProbeSession() {
        metal_omp_probe_end();
    }
    ProbeSession(const ProbeSession&) = delete;
    ProbeSession& operator=(const ProbeSession&) = delete;
};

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

template <typename ExceptionType, typename Callable>
bool throws(Callable&& callable) {
    try {
        callable();
    } catch (const ExceptionType&) {
        return true;
    }
    return false;
}

// Runs body with host-loop recording enabled on this thread, then checks that
// every observed OpenMP loop ran in a team of exactly expected_team_size and
// that omp_get_max_threads() was not changed by the operator.
template <typename Callable>
bool run_observed(const char* label, int expected_team_size, std::size_t min_loops, Callable&& body) {
    const int max_before = omp_get_max_threads();
    bool body_ok = false;
    {
        ProbeSession session;
        body_ok = body();
    }
    bool ok = body_ok;

    const int max_after = omp_get_max_threads();
    if (max_after != max_before) {
        std::cerr << label << ": omp_get_max_threads changed from " << max_before << " to " << max_after << "\n";
        ok = false;
    }

    std::size_t count = 0;
    const int* teams = metal_omp_probe_teams(&count);
    if (count < min_loops) {
        std::cerr << label << ": expected at least " << min_loops << " host OpenMP loops, observed " << count << "\n";
        ok = false;
    }
    for (std::size_t idx = 0; idx < count; ++idx) {
        if (teams[idx] != expected_team_size) {
            std::cerr << label << ": OpenMP loop " << idx << " ran with team size " << teams[idx] << ", expected "
                      << expected_team_size << " (" << count << " loops observed)\n";
            ok = false;
        }
    }
    return ok;
}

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

gcta_linalg::ExecutionContext make_context(int num_threads) {
    gcta_linalg::ExecutionContext ctx;
    ctx.num_threads = num_threads;
    ctx.backend = gcta_linalg::BackendKind::Metal;
    ctx.device_id = 0;
    return ctx;
}

bool check_gemm_threads() {
    // In-core path: 320x320 matrices exceed the 65536-element pack/unpack gate,
    // and beta != 0 packs output too (4 loops per gemm call).
    const Eigen::Index m_dim = 320;
    const Eigen::Index n_dim = 320;
    const Eigen::Index k_dim = 320;
    const Eigen::MatrixXf lhs = make_pattern_float(m_dim, k_dim);
    const Eigen::MatrixXf rhs = make_pattern_float(k_dim, n_dim);
    const Eigen::MatrixXf c0 = make_pattern_float(m_dim, n_dim);
    const float alpha = 1.25f;
    const float beta = 0.5f;
    const Eigen::MatrixXd ref =
        static_cast<double>(alpha) * (lhs.cast<double>() * rhs.cast<double>()) + static_cast<double>(beta) * c0.cast<double>();
    const double ref_norm = ref.norm();

    for (const auto& config : std::vector<std::pair<int, int>>{{1, 1}, {2, 2}, {4, 4}, {0, 4}}) {
        const gcta_linalg::ExecutionContext ctx = make_context(config.first);
        const std::string label = "gemm in-core num_threads=" + std::to_string(config.first);
        if (!run_observed(label.c_str(), config.second, 4, [&] {
                Eigen::MatrixXf out = c0;
                gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(lhs),
                                  gcta_linalg::ConstMatrixView<float>(rhs), gcta_linalg::MatrixView<float>(out),
                                  gcta_linalg::Transpose::No, gcta_linalg::Transpose::No, alpha, beta);
                const double rel_err = (out.cast<double>() - ref).norm() / ref_norm;
                if (!(rel_err < 1e-5)) {
                    std::cerr << label << ": numeric mismatch rel_err=" << rel_err << "\n";
                    return false;
                }
                return true;
            })) {
            return false;
        }
    }

    // Out-of-core tiled path: pack_submatrix_float_into and
    // unpack_submatrix_float. A 4 MiB budget tiles 1024x1024x1024 into 256x512
    // output blocks whose submatrix packs stay above 65536 elements.
    const Eigen::Index big = 1024;
    const Eigen::MatrixXf big_lhs = make_pattern_float(big, big);
    const Eigen::MatrixXf big_rhs = make_pattern_float(big, big);
    const Eigen::MatrixXf big_c0 = make_pattern_float(big, big);
    const Eigen::MatrixXd big_ref = 1.25 * (big_lhs.cast<double>() * big_rhs.cast<double>()) + 0.5 * big_c0.cast<double>();
    const double big_ref_norm = big_ref.norm();
    {
        MetalBudgetOverride budget("4194304");
        for (const auto& config : std::vector<std::pair<int, int>>{{1, 1}, {4, 4}, {0, 4}}) {
            const gcta_linalg::ExecutionContext ctx = make_context(config.first);
            const std::string label = "gemm tiled num_threads=" + std::to_string(config.first);
            if (!run_observed(label.c_str(), config.second, 8, [&] {
                    Eigen::MatrixXf out = big_c0;
                    gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(big_lhs),
                                      gcta_linalg::ConstMatrixView<float>(big_rhs),
                                      gcta_linalg::MatrixView<float>(out), gcta_linalg::Transpose::No,
                                      gcta_linalg::Transpose::No, 1.25f, 0.5f);
                    const double rel_err = (out.cast<double>() - big_ref).norm() / big_ref_norm;
                    if (!(rel_err < 1e-5)) {
                        std::cerr << label << ": numeric mismatch rel_err=" << rel_err << "\n";
                        return false;
                    }
                    return true;
                })) {
                return false;
            }
        }
    }
    return true;
}

bool check_syrk_threads() {
    // order = 512 >= 256 activates scatter_lower_from_mps_float (schedule(dynamic))
    // and 512*256 = 131072 >= 65536 activates pack_colmajor_float_into.
    const Eigen::Index order = 512;
    const Eigen::Index inner = 256;
    const Eigen::MatrixXf input = make_pattern_float(order, inner);
    const Eigen::MatrixXf base_out = make_pattern_float(order, order);
    const float alpha = 1.5f;
    const float beta = 0.5f;
    const Eigen::MatrixXd ref_xx = input.cast<double>() * input.cast<double>().transpose();
    const float sentinel = -12345.25f;

    for (const auto& config : std::vector<std::pair<int, int>>{{1, 1}, {2, 2}, {4, 4}, {0, 4}}) {
        const gcta_linalg::ExecutionContext ctx = make_context(config.first);
        const std::string label = "syrk num_threads=" + std::to_string(config.first);
        if (!run_observed(label.c_str(), config.second, 2, [&] {
                Eigen::MatrixXf out = base_out;
                for (Eigen::Index col = 0; col < order; ++col) {
                    for (Eigen::Index row = 0; row < col; ++row) out(row, col) = sentinel;
                }
                gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(input),
                                        gcta_linalg::MatrixView<float>(out), alpha, beta);
                for (Eigen::Index col = 0; col < order; ++col) {
                    for (Eigen::Index row = 0; row < order; ++row) {
                        if (row < col) {
                            if (out(row, col) != sentinel) {
                                std::cerr << label << ": strict upper triangle modified\n";
                                return false;
                            }
                            continue;
                        }
                        const double expected = static_cast<double>(alpha) * ref_xx(row, col) +
                                                static_cast<double>(beta) * static_cast<double>(base_out(row, col));
                        const double tolerance = 1e-3 + 1e-5 * std::abs(expected);
                        if (std::abs(static_cast<double>(out(row, col)) - expected) > tolerance) {
                            std::cerr << label << ": value mismatch at (" << row << "," << col << ")\n";
                            return false;
                        }
                    }
                }
                return true;
            })) {
            return false;
        }
    }
    return true;
}

bool build_folded_problem(Eigen::Index num_samples, Eigen::MatrixXf& packed, Eigen::MatrixXf& cross,
                          Eigen::VectorXf& diagonal, Eigen::MatrixXd& dense_ref) {
    const Eigen::Index half = (num_samples + 1) / 2;
    const Eigen::MatrixXf base = make_pattern_float(num_samples, num_samples);
    const Eigen::MatrixXf dense = (base * base.transpose()) / static_cast<float>(num_samples);
    packed = Eigen::MatrixXf::Zero(half, half);
    cross = Eigen::MatrixXf::Zero(half, half);
    diagonal = dense.diagonal();
    for (Eigen::Index row = 0; row < num_samples; ++row) {
        for (Eigen::Index col = 0; col < row; ++col) {
            if (row < half) packed(row, col) = dense(row, col);
            else if (col < half) cross(row - half, col) = dense(row, col);
            else packed(col - half, row - half) = dense(row, col);
        }
    }
    dense_ref = dense.cast<double>();
    return true;
}

bool make_folded_or_error(const gcta_linalg::ExecutionContext& ctx, Eigen::MatrixXf packed, Eigen::MatrixXf cross,
                          Eigen::VectorXf diagonal, std::unique_ptr<const gcta_linalg::SymmetricOperator<float>>& op) {
    op = gcta_linalg::make_symmetric<float>(ctx, std::move(packed), std::move(cross), std::move(diagonal));
    return op != nullptr;
}

bool check_folded_threads() {
    // num_samples = 1025 gives top_count = 513 (>= 256 constructor gate) and
    // bottom_count = 512; rhs width 160 keeps top/bottom slabs above the 65536
    // pack/unpack gate (512 * 160 = 81920).
    const Eigen::Index num_samples = 1025;
    Eigen::MatrixXf packed_proto;
    Eigen::MatrixXf cross_proto;
    Eigen::VectorXf diag_proto;
    Eigen::MatrixXd dense_ref;
    if (!build_folded_problem(num_samples, packed_proto, cross_proto, diag_proto, dense_ref)) return false;
    const Eigen::MatrixXf rhs = make_pattern_float(num_samples, 160);
    const Eigen::MatrixXd ref = dense_ref * rhs.cast<double>();
    const double ref_norm = ref.norm();

    // Construction-time materialization and cross pack loops use the
    // construction context's num_threads.
    for (const auto& config : std::vector<std::pair<int, int>>{{1, 1}, {2, 2}, {4, 4}, {0, 4}}) {
        const gcta_linalg::ExecutionContext make_ctx = make_context(config.first);
        std::unique_ptr<const gcta_linalg::SymmetricOperator<float>> op;
        const std::string label = "folded construct num_threads=" + std::to_string(config.first);
        if (!run_observed(label.c_str(), config.second, 3, [&] {
                return make_folded_or_error(make_ctx, packed_proto, cross_proto, diag_proto, op);
            })) {
            return false;
        }
    }

    // Folded apply must use the per-call context, not the construction context
    // or ambient OpenMP default: cross construction/call counts in both
    // directions plus num_threads = 0 and context-free apply(rhs).
    for (const int construct_threads : {1, 4}) {
        const gcta_linalg::ExecutionContext make_ctx = make_context(construct_threads);
        const auto op = gcta_linalg::make_symmetric<float>(make_ctx, Eigen::MatrixXf(packed_proto),
                                                           Eigen::MatrixXf(cross_proto), Eigen::VectorXf(diag_proto));
        for (const int call_threads : {1, 2, 4, 0}) {
            const gcta_linalg::ExecutionContext call_ctx = make_context(call_threads);
            const int expected_team = call_threads > 0 ? call_threads : 4;
            const std::string label = "folded apply construct=" + std::to_string(construct_threads) +
                                      " call num_threads=" + std::to_string(call_threads);
            if (!run_observed(label.c_str(), expected_team, 4, [&] {
                    const Eigen::MatrixXf prod = op->apply(call_ctx, rhs);
                    const double rel_err = (prod.cast<double>() - ref).norm() / ref_norm;
                    if (!(rel_err < 3e-6)) {
                        std::cerr << label << ": numeric mismatch rel_err=" << rel_err << "\n";
                        return false;
                    }
                    return true;
                })) {
                return false;
            }
        }

        const std::string default_label =
            "folded apply(rhs) construct=" + std::to_string(construct_threads) + " ambient default";
        if (!run_observed(default_label.c_str(), 4, 4, [&] {
                const Eigen::MatrixXf prod = op->apply(rhs);
                return (prod.cast<double>() - ref).norm() / ref_norm < 3e-6;
            })) {
            return false;
        }
    }
    return true;
}

bool check_partitioned_threads() {
    // part_first = part_rows = 300, marker blocks of 120 and 140 columns: part
    // and lead casts both stay >= 32768 elements, and finish casts 300x600.
    const Eigen::Index total = 600;
    const Eigen::Index part_first = 300;
    const std::vector<Eigen::MatrixXd> blocks = {
        make_pattern_float(total, 120).cast<double>(),
        make_pattern_float(total, 140).cast<double>(),
    };

    for (const auto& config : std::vector<std::pair<int, int>>{{1, 1}, {2, 2}, {4, 4}, {0, 4}}) {
        const gcta_linalg::ExecutionContext make_ctx = make_context(config.first);
        const std::string suffix = " constructor num_threads=" + std::to_string(config.first);
        for (const bool whole_diag : {false, true}) {
            const Eigen::Index first_row = whole_diag ? 0 : part_first;
            const Eigen::Index rows = total - first_row;
            Eigen::MatrixXd expected_part = Eigen::MatrixXd::Zero(rows, total);
            for (const Eigen::MatrixXd& block : blocks) {
                expected_part += (block * block.transpose()).bottomRows(rows);
            }
            gcta_linalg::Buffer<double> grm(rows, total);
            grm.view().map().setZero();
            auto acc = gcta_linalg::make_partitioned_grm_accumulator(make_ctx, first_row, rows, grm.view());
            const std::size_t expected_acc_loops = whole_diag ? 1 : 2;
            for (std::size_t block_idx = 0; block_idx < blocks.size(); ++block_idx) {
                const Eigen::MatrixXd& block = blocks[block_idx];
                const std::string label = "grm accumulate block " + std::to_string(block_idx) + suffix +
                                          (whole_diag ? " part_first=0" : " part_first=300");
                if (!run_observed(label.c_str(), config.second, expected_acc_loops, [&] {
                        acc->accumulate(gcta_linalg::ConstMatrixView<double>(block));
                        return true;
                    })) {
                    return false;
                }
            }
            const std::string finish_label = "grm finish" + suffix + (whole_diag ? " part_first=0" : " part_first=300");
            if (!run_observed(finish_label.c_str(), config.second, 1, [&] {
                    acc->finish(grm.view());
                    return true;
                })) {
                return false;
            }
            for (Eigen::Index row = 0; row < rows; ++row) {
                for (Eigen::Index col = 0; col <= first_row + row; ++col) {
                    const double diff = std::abs(grm.view()(row, col) - expected_part(row, col));
                    const double tolerance = 1e-3 + 1e-5 * std::abs(expected_part(row, col));
                    if (!(diff <= tolerance)) {
                        std::cerr << finish_label << ": GRM mismatch at (" << row << "," << col << ") actual="
                                  << grm.view()(row, col) << " expected=" << expected_part(row, col) << "\n";
                        return false;
                    }
                }
            }
        }
    }
    return true;
}

bool check_ld_window_threads() {
    // current 512x128 and max_next_need = 128 keep both double->float casts at
    // 512*128 = 65536 >= 32768 elements.
    const Eigen::Index num_samples = 512;
    const Eigen::Index nc1 = 128;
    const Eigen::Index nc2 = 128;
    const Eigen::MatrixXd cur = make_pattern_float(num_samples, nc1).cast<double>();
    const Eigen::MatrixXd nxt = make_pattern_float(num_samples, nc2).cast<double>();
    const double alpha = 1.0 / static_cast<double>(num_samples);
    const std::vector<uint32_t> bands(static_cast<std::size_t>(nc1), 300U);

    auto collect = [&](const gcta_linalg::ExecutionContext& run_ctx) {
        std::vector<std::vector<float>> rows(static_cast<std::size_t>(nc1));
        gcta_linalg::compute_ld_window(
            run_ctx, gcta_linalg::ConstMatrixView<double>(cur), gcta_linalg::ConstMatrixView<double>(nxt), alpha,
            bands, [&](int row_start, int block_rows, int stride, int need, const float* within, const float* cross) {
                for (int col = 0; col < block_rows; ++col) {
                    const int marker = row_start + col;
                    const uint32_t band = bands[static_cast<std::size_t>(marker)];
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

    const auto cpu_rows = collect(gcta_linalg::ExecutionContext{});
    for (const auto& config : std::vector<std::pair<int, int>>{{1, 1}, {4, 4}, {0, 4}}) {
        const gcta_linalg::ExecutionContext ctx = make_context(config.first);
        std::vector<std::vector<float>> gpu_rows;
        const std::string label = "compute_ld_window num_threads=" + std::to_string(config.first);
        if (!run_observed(label.c_str(), config.second, 2, [&] {
                gpu_rows = collect(ctx);
                return true;
            })) {
            return false;
        }
        if (gpu_rows.size() != cpu_rows.size()) return false;
        for (std::size_t row = 0; row < cpu_rows.size(); ++row) {
            if (gpu_rows[row].size() != cpu_rows[row].size()) return false;
            for (std::size_t col = 0; col < cpu_rows[row].size(); ++col) {
                if (std::abs(cpu_rows[row][col] - gpu_rows[row][col]) > 1e-5) {
                    std::cerr << label << ": LD strip mismatch at (" << row << "," << col << ")\n";
                    return false;
                }
            }
        }
    }
    return true;
}

bool check_default_icv_and_negative() {
    // num_threads = 0 tracks omp_get_max_threads() rather than a cached env
    // value: temporarily set ICV nthreads-var to 3 on this thread (restored to
    // 4), and verify loops use 3 threads without mutating that ICV.
    omp_set_num_threads(3);
    if (omp_get_max_threads() != 3) {
        std::cerr << "failed to set test thread omp_get_max_threads to 3\n";
        return false;
    }
    const gcta_linalg::ExecutionContext default_ctx = make_context(0);
    const Eigen::MatrixXf lhs = make_pattern_float(300, 300);
    const Eigen::MatrixXf rhs = make_pattern_float(300, 300);
    Eigen::MatrixXf out = Eigen::MatrixXf::Zero(300, 300);
    const bool observed_ok = run_observed("gemm num_threads=0 under ICV 3", 3, 4, [&] {
        gcta_linalg::gemm(default_ctx, gcta_linalg::ConstMatrixView<float>(lhs),
                          gcta_linalg::ConstMatrixView<float>(rhs), gcta_linalg::MatrixView<float>(out),
                          gcta_linalg::Transpose::No, gcta_linalg::Transpose::No, 1.0f, 0.5f);
        return out.norm() > 0.0f;
    });
    omp_set_num_threads(4);
    if (!observed_ok || omp_get_max_threads() != 4) {
        std::cerr << "num_threads=0 did not honor or preserve omp_get_max_threads\n";
        return false;
    }

    const gcta_linalg::ExecutionContext neg_ctx = make_context(-1);
    const Eigen::MatrixXf out_init = Eigen::MatrixXf::Zero(300, 300);
    Eigen::MatrixXf out_copy = out_init;
    Eigen::MatrixXd grm_init = Eigen::MatrixXd::Zero(4, 4);
    const std::vector<uint32_t> bands(4, 2U);
    const bool gemm_rejected = throws<std::invalid_argument>([&] {
        gcta_linalg::gemm(neg_ctx, gcta_linalg::ConstMatrixView<float>(lhs), gcta_linalg::ConstMatrixView<float>(rhs),
                          gcta_linalg::MatrixView<float>(out_copy));
    });
    out_copy = out_init;
    const bool syrk_rejected = throws<std::invalid_argument>([&] {
        gcta_linalg::syrk_lower(neg_ctx, gcta_linalg::ConstMatrixView<float>(lhs),
                                gcta_linalg::MatrixView<float>(out_copy));
    });
    const bool ld_rejected = throws<std::invalid_argument>([&] {
        gcta_linalg::compute_ld_window(neg_ctx, gcta_linalg::ConstMatrixView<double>(grm_init),
                                       gcta_linalg::ConstMatrixView<double>(grm_init), 1.0, bands,
                                       [](int, int, int, int, const float*, const float*) {});
    });
    const bool acc_rejected = throws<std::invalid_argument>([&] {
        (void)gcta_linalg::make_partitioned_grm_accumulator(neg_ctx, 0, 4, gcta_linalg::MatrixView<double>(grm_init));
    });
    bool folded_apply_rejected = false;
    {
        Eigen::MatrixXf packed_proto;
        Eigen::MatrixXf cross_proto;
        Eigen::VectorXf diag_proto;
        Eigen::MatrixXd dense_ref;
        build_folded_problem(16, packed_proto, cross_proto, diag_proto, dense_ref);
        const gcta_linalg::ExecutionContext ok_ctx = make_context(1);
        const auto op = gcta_linalg::make_symmetric<float>(ok_ctx, std::move(packed_proto), std::move(cross_proto),
                                                           std::move(diag_proto));
        folded_apply_rejected = throws<std::invalid_argument>([&] { (void)op->apply(neg_ctx, Eigen::MatrixXf(16, 2)); });
    }
    return gemm_rejected && syrk_rejected && ld_rejected && acc_rejected && folded_apply_rejected;
}

} // namespace

int main() {
    omp_set_dynamic(0);
    if (omp_get_max_threads() != 4) {
        std::cerr << "linalg_metal_threads_test expects ambient OMP_NUM_THREADS=4 (omp_get_max_threads="
                  << omp_get_max_threads() << ")\n";
        return 1;
    }

    gcta_linalg::ExecutionContext probe_ctx = make_context(1);
    try {
        gcta_linalg::require_backend(probe_ctx);
    } catch (const std::runtime_error& error) {
        std::cout << "SKIP: " << error.what() << "\n";
        return 77;
    }

    if (!check_gemm_threads()) return 1;
    if (!check_syrk_threads()) return 2;
    if (!check_folded_threads()) return 3;
    if (!check_partitioned_threads()) return 4;
    if (!check_ld_window_threads()) return 5;
    if (!check_default_icv_and_negative()) return 6;

    if (omp_get_max_threads() != 4) {
        std::cerr << "process omp_get_max_threads changed from ambient 4\n";
        return 7;
    }
    std::cout << "linalg_metal_threads_test: all checks passed\n";
    return 0;
}
