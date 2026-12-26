// Real Metal regression for DeviceFoldedMetal's RHS vector cache rebuild:
// normal width switching and retry after injected shared-buffer allocation
// failures. Fault injection swizzles -[MTLDevice newBufferWithLength:options:]
// on this test thread only; production code and environment stay unchanged.
// Returns 77 (CTest skip) when built on a host without an available Metal GPU.

#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "linalg/LdWindow.h"
#include "linalg/MakeSymmetric.h"
#include "linalg/Syrk.h"
#include "linalg/SymmetricOperator.hpp"
#include "backend/metal/metal_test_init.h"

#include <Eigen/Dense>
#include <Foundation/Foundation.h>
#include <Metal/Metal.h>
#include <MetalPerformanceShaders/MetalPerformanceShaders.h>
#include <objc/runtime.h>

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

// -newBufferWithLength:options: is in the ObjC "new" family, so both the
// original IMP and the replacement must return a +1 retained buffer to ARC.
typedef id<MTLBuffer> (*NewBufferWithLengthFn)(id, SEL, NSUInteger, MTLResourceOptions) NS_RETURNS_RETAINED;

NewBufferWithLengthFn original_new_buffer_fn = nullptr;

thread_local NSUInteger target_top_bytes = 0;
thread_local NSUInteger target_bot_bytes = 0;
thread_local int fail_on_match = -1;
thread_local int match_count = 0;

id<MTLBuffer> fault_injecting_new_buffer(id self_obj, SEL cmd, NSUInteger length, MTLResourceOptions options)
    NS_RETURNS_RETAINED;

id<MTLBuffer> fault_injecting_new_buffer(id self_obj, SEL cmd, NSUInteger length, MTLResourceOptions options) {
    // Match only the shared buffers sized for ensure_vector_cache's target
    // width, so internal MPS allocations never see a failed allocation.
    const bool matches_target =
        length > 0 && (length == target_top_bytes || length == target_bot_bytes) &&
        (options & MTLResourceStorageModeMask) == MTLResourceStorageModeShared;
    if (matches_target) {
        ++match_count;
        if (match_count == fail_on_match) {
            return nil;
        }
    }
    return original_new_buffer_fn(self_obj, cmd, length, options);
}

class NewBufferSwizzleGuard {
  public:
    explicit NewBufferSwizzleGuard(id<MTLDevice> device) {
        Class device_class = [device class];
        const SEL selector = @selector(newBufferWithLength:options:);
        Method inherited_method = class_getInstanceMethod(device_class, selector);
        original_imp_ = method_getImplementation(inherited_method);
        original_new_buffer_fn = reinterpret_cast<NewBufferWithLengthFn>(original_imp_);
        if (!class_addMethod(device_class, selector, reinterpret_cast<IMP>(&fault_injecting_new_buffer),
                             method_getTypeEncoding(inherited_method))) {
            method_setImplementation(class_getInstanceMethod(device_class, selector),
                                     reinterpret_cast<IMP>(&fault_injecting_new_buffer));
        }
        own_method_ = class_getInstanceMethod(device_class, selector);
    }

    ~NewBufferSwizzleGuard() {
        method_setImplementation(own_method_, original_imp_);
        original_new_buffer_fn = nullptr;
    }

    NewBufferSwizzleGuard(const NewBufferSwizzleGuard&) = delete;
    NewBufferSwizzleGuard& operator=(const NewBufferSwizzleGuard&) = delete;

  private:
    Method own_method_ = nullptr;
    IMP original_imp_ = nullptr;
};

// Disarms fail_on_match on scope exit, including exception unwinding.
struct FailureArmer {
    explicit FailureArmer(int fail_at) {
        match_count = 0;
        fail_on_match = fail_at;
    }
    ~FailureArmer() {
        fail_on_match = -1;
    }
    FailureArmer(const FailureArmer&) = delete;
    FailureArmer& operator=(const FailureArmer&) = delete;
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

NSUInteger vector_row_bytes(Eigen::Index rows) {
    return [MPSMatrixDescriptor rowBytesForColumns:static_cast<NSUInteger>(rows) dataType:MPSDataTypeFloat32];
}

bool check_product(const gcta_linalg::SymmetricOperator<float>& op, const gcta_linalg::ExecutionContext& ctx,
                   const Eigen::MatrixXd& dense, const Eigen::MatrixXf& rhs, const std::string& label) {
    const Eigen::MatrixXf product = op.apply(ctx, rhs);
    const Eigen::MatrixXd reference = dense * rhs.cast<double>();
    const double rel_err = (product.cast<double>() - reference).norm() / std::max(1.0, reference.norm());
    if (product.rows() != rhs.rows() || product.cols() != rhs.cols() || !(rel_err < 3e-6)) {
        std::cerr << "Folded Metal apply mismatch (" << label << "): shape=" << product.rows() << "x" << product.cols()
                  << " rel_err=" << rel_err << "\n";
        return false;
    }
    return true;
}

bool run_cache_recovery_case(const gcta_linalg::ExecutionContext& ctx, Eigen::Index num_samples) {
    const Eigen::Index top_count = (num_samples + 1) / 2;
    const Eigen::Index bottom_count = num_samples - top_count;
    Eigen::MatrixXf base = make_pattern_float(num_samples, num_samples);
    const Eigen::MatrixXd dense =
        ((base * base.transpose()) / static_cast<float>(num_samples)).cast<double>();
    Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(top_count, top_count);
    Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(top_count, top_count);
    Eigen::VectorXf diag = dense.diagonal().cast<float>();
    for (Eigen::Index row = 0; row < num_samples; ++row) {
        for (Eigen::Index col = 0; col < row; ++col) {
            const float value = static_cast<float>(dense(row, col));
            if (row < top_count) packed(row, col) = value;
            else if (col < top_count) cross(row - top_count, col) = value;
            else packed(col - top_count, row - top_count) = value;
        }
    }
    const auto op = gcta_linalg::make_symmetric(ctx, std::move(packed), std::move(cross), std::move(diag));

    const Eigen::Index warm_cols = 5;
    const Eigen::Index target_cols = 9;
    const Eigen::MatrixXf warm_rhs = make_pattern_float(num_samples, warm_cols);
    const Eigen::MatrixXf target_rhs = make_pattern_float(num_samples, target_cols);
    const Eigen::MatrixXf third_rhs = make_pattern_float(num_samples, 13);
    const Eigen::MatrixXf empty_rhs(num_samples, 0);

    // Switch widths back and forth on a fresh operator without fault injection.
    const std::vector<Eigen::Index> switch_widths = {3, warm_cols, warm_cols, 3, 1, target_cols, warm_cols};
    for (const Eigen::Index width : switch_widths) {
        const Eigen::MatrixXf width_rhs = make_pattern_float(num_samples, width);
        if (!check_product(*op, ctx, dense, width_rhs, "normal width switch")) return false;
    }
    if (!check_product(*op, ctx, dense, warm_rhs, "initial warm width")) return false;

    target_top_bytes = static_cast<NSUInteger>(target_cols) * vector_row_bytes(top_count);
    target_bot_bytes = bottom_count > 0 ? static_cast<NSUInteger>(target_cols) * vector_row_bytes(bottom_count) : 0;
    const int expected_vector_buffers = bottom_count > 0 ? 4 : 2;

    @autoreleasepool {
        id<MTLDevice> device = MTLCreateSystemDefaultDevice();
        NewBufferSwizzleGuard guard(device);

        // Calibrate the byte-size filter against one uninjected rebuild so the
        // fault indices below provably correspond to x_top, y_top, x_bot, y_bot.
        fail_on_match = -1;
        match_count = 0;
        if (!check_product(*op, ctx, dense, target_rhs, "uninjected target build")) return false;
        if (match_count != expected_vector_buffers) {
            std::cerr << "Expected " << expected_vector_buffers << " vector buffer allocations for n=" << num_samples
                      << ", observed " << match_count << "\n";
            return false;
        }

        for (int fail_at = 1; fail_at <= expected_vector_buffers; ++fail_at) {
            // Prime cached_num_cols_ with warm_cols so the failure leaves a stale
            // warm_cols behind unless ensure_vector_cache invalidates it.
            if (!check_product(*op, ctx, dense, warm_rhs, "pre-failure warm width")) return false;

            bool caught_alloc_error = false;
            bool caught_unexpected = false;
            {
                FailureArmer armer(fail_at);
                try {
                    (void)op->apply(ctx, target_rhs);
                } catch (const std::runtime_error& error) {
                    caught_alloc_error = std::string(error.what()).find("DeviceFolded(metal): Metal shared buffer allocation failed") !=
                                         std::string::npos;
                } catch (...) {
                    caught_unexpected = true;
                }
            }
            const int observed_matches = match_count;
            if (!caught_alloc_error || caught_unexpected || observed_matches != fail_at) {
                std::cerr << "Injected failure did not trigger shared-buffer allocation error at buffer " << fail_at
                          << " for n=" << num_samples << " (match_count=" << observed_matches << ")\n";
                return false;
            }

            // A zero-column call skips ensure_vector_cache and must not clear or
            // mask a stale width tag left by the failed rebuild.
            const Eigen::MatrixXf empty_product = op->apply(ctx, empty_rhs);
            if (empty_product.rows() != num_samples || empty_product.cols() != 0) {
                std::cerr << "Zero-column apply after failure returned wrong shape\n";
                return false;
            }

            // Retry the old cached width first: a stale cached_num_cols_ would
            // skip the rebuild and pack/encode against nil or partial objects.
            if (!check_product(*op, ctx, dense, warm_rhs, "retry old width after failed rebuild")) {
                std::cerr << "Failed after injected buffer " << fail_at << " for n=" << num_samples << "\n";
                return false;
            }
            if (!check_product(*op, ctx, dense, target_rhs, "retry target width after failed rebuild") ||
                !check_product(*op, ctx, dense, third_rhs, "switch to third width after recovery")) {
                return false;
            }
        }
    }

    // Device and operator remain healthy after unswizzling.
    return check_product(*op, ctx, dense, warm_rhs, "post-unswizzle warm width") &&
           check_product(*op, ctx, dense, target_rhs, "post-unswizzle target width");
}

// Reusable std::thread barrier so parked persistent threads still own their
// thread caches while the main thread samples currentAllocatedSize.
class ThreadBarrier {
  public:
    explicit ThreadBarrier(int parties) : parties_(parties) {
    }

    void arrive_and_wait() {
        std::unique_lock<std::mutex> lock(mutex_);
        const int phase = phase_;
        ++count_;
        if (count_ == parties_) {
            count_ = 0;
            ++phase_;
            cv_.notify_all();
        } else {
            cv_.wait(lock, [&] { return phase_ != phase; });
        }
    }

  private:
    std::mutex mutex_;
    std::condition_variable cv_;
    int count_ = 0;
    int phase_ = 0;
    int parties_ = 0;
};

void run_large_slot_ops(const gcta_linalg::ExecutionContext& ctx) {
    @autoreleasepool {
        const Eigen::Index gemm_order = 4096;
        const Eigen::Index gemm_inner = 2048;
        Eigen::MatrixXf lhs = make_pattern_float(gemm_order, gemm_inner);
        Eigen::MatrixXf rhs = make_pattern_float(gemm_inner, gemm_order);
        Eigen::MatrixXf out(gemm_order, gemm_order);
        gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(lhs), gcta_linalg::ConstMatrixView<float>(rhs),
                          gcta_linalg::MatrixView<float>(out));

        const Eigen::Index syrk_order = 4096;
        Eigen::MatrixXf syrk_in = make_pattern_float(syrk_order, 1024);
        Eigen::MatrixXf syrk_out(syrk_order, syrk_order);
        gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(syrk_in),
                                gcta_linalg::MatrixView<float>(syrk_out));

        const Eigen::Index samples = 256;
        const Eigen::Index markers = 4096;
        const Eigen::MatrixXd cur = make_pattern_float(samples, markers).cast<double>();
        const Eigen::MatrixXd nxt = make_pattern_float(samples, 1024).cast<double>();
        std::vector<uint32_t> bands(static_cast<std::size_t>(markers), 6000U);
        gcta_linalg::compute_ld_window(
            ctx, gcta_linalg::ConstMatrixView<double>(cur), gcta_linalg::ConstMatrixView<double>(nxt), 0.01, bands,
            [](int, int, int, int, const float*, const float*) {});
    }
}

void run_small_slot_ops(const gcta_linalg::ExecutionContext& ctx) {
    @autoreleasepool {
        const Eigen::Index small_order = 64;
        Eigen::MatrixXf lhs = make_pattern_float(small_order, small_order);
        Eigen::MatrixXf rhs = make_pattern_float(small_order, small_order);
        Eigen::MatrixXf out(small_order, small_order);
        gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(lhs), gcta_linalg::ConstMatrixView<float>(rhs),
                          gcta_linalg::MatrixView<float>(out));
        Eigen::MatrixXf syrk_out(small_order, small_order);
        gcta_linalg::syrk_lower(ctx, gcta_linalg::ConstMatrixView<float>(lhs),
                                gcta_linalg::MatrixView<float>(syrk_out));
        const Eigen::MatrixXd cur = make_pattern_float(32, 32).cast<double>();
        std::vector<uint32_t> bands(32, 32U);
        gcta_linalg::compute_ld_window(
            ctx, gcta_linalg::ConstMatrixView<double>(cur), gcta_linalg::ConstMatrixView<double>(cur), 0.01, bands,
            [](int, int, int, int, const float*, const float*) {});
    }
}

bool run_scratch_cache_limit_case(id<MTLDevice> device) {
    const std::size_t per_buffer_cap =
        std::min<std::size_t>(static_cast<std::size_t>(256) * 1024 * 1024,
                              static_cast<std::size_t>([device recommendedMaxWorkingSetSize]) / 4);
    const NSUInteger allowed_retained_bytes = static_cast<NSUInteger>(2 * per_buffer_cap + (64ULL << 20));

    gcta_linalg::ExecutionContext warm_ctx;
    warm_ctx.backend = gcta_linalg::BackendKind::Metal;
    warm_ctx.device_id = 0;
    warm_ctx.num_threads = 1;
    @autoreleasepool {
        run_small_slot_ops(warm_ctx);
    }
    const NSUInteger base_allocated = [device currentAllocatedSize];

    // Four persistent threads each stage ~300 MiB across operator slots; an
    // unbounded per-thread pool retains >1 GiB here. All threads stay parked at
    // the barrier while the main thread reads Metal's allocated bytes.
    constexpr int RETAIN_THREADS = 4;
    ThreadBarrier barrier(RETAIN_THREADS + 1);
    std::atomic<bool> worker_failed{false};
    std::vector<std::thread> workers;
    for (int worker_idx = 0; worker_idx < RETAIN_THREADS; ++worker_idx) {
        workers.emplace_back([&barrier, &worker_failed] {
            try {
                gcta_linalg::ExecutionContext ctx;
                ctx.backend = gcta_linalg::BackendKind::Metal;
                ctx.device_id = 0;
                ctx.num_threads = 1;
                run_large_slot_ops(ctx);
            } catch (...) {
                worker_failed.store(true);
            }
            barrier.arrive_and_wait();
            try {
                gcta_linalg::ExecutionContext ctx;
                ctx.backend = gcta_linalg::BackendKind::Metal;
                ctx.device_id = 0;
                ctx.num_threads = 1;
                run_small_slot_ops(ctx);
            } catch (...) {
                worker_failed.store(true);
            }
            barrier.arrive_and_wait();
        });
    }

    barrier.arrive_and_wait();
    const NSUInteger after_large = [device currentAllocatedSize];
    barrier.arrive_and_wait();
    const NSUInteger after_small = [device currentAllocatedSize];
    for (std::thread& worker : workers) worker.join();

    if (worker_failed.load()) {
        std::cerr << "Metal scratch cache retention worker threw\n";
        return false;
    }
    if (after_large - base_allocated > allowed_retained_bytes || after_small - base_allocated > allowed_retained_bytes) {
        std::cerr << "Metal scratch cache exceeded total retained-byte cap: after_large="
                  << (after_large - base_allocated) / (1024 * 1024)
                  << " MiB after_small=" << (after_small - base_allocated) / (1024 * 1024)
                  << " MiB cap=" << allowed_retained_bytes / (1024 * 1024) << " MiB\n";
        return false;
    }

    // Concurrent cross-thread eviction pressure: 8 threads repeatedly allocate
    // more combined scratch than the pool cap so other threads' cached slots are
    // evicted while in use; every result must still match a double oracle.
    constexpr int STRESS_THREADS = 8;
    constexpr int STRESS_ITERS = 6;
    std::vector<int> errors(static_cast<std::size_t>(STRESS_THREADS), 0);
    std::vector<std::thread> stress_workers;
    for (int worker_idx = 0; worker_idx < STRESS_THREADS; ++worker_idx) {
        stress_workers.emplace_back([worker_idx, &errors] {
            try {
                gcta_linalg::ExecutionContext ctx;
                ctx.backend = gcta_linalg::BackendKind::Metal;
                ctx.device_id = 0;
                ctx.num_threads = 1;
                for (int iter = 0; iter < STRESS_ITERS; ++iter) {
                    @autoreleasepool {
                        const Eigen::Index rows_count = 3072 + ((worker_idx + iter) % 3) * 256;
                        const Eigen::Index cols_count = 2816 + ((worker_idx + iter) % 2) * 256;
                        const Eigen::Index inner = 1024;
                        const Eigen::MatrixXf lhs = make_pattern_float(rows_count, inner);
                        const Eigen::MatrixXf rhs = make_pattern_float(inner, cols_count);
                        Eigen::MatrixXf out(rows_count, cols_count);
                        out.setConstant(2.0f);
                        gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(lhs),
                                          gcta_linalg::ConstMatrixView<float>(rhs), gcta_linalg::MatrixView<float>(out),
                                          gcta_linalg::Transpose::No, gcta_linalg::Transpose::No, 1.0f, 0.5f);
                        const Eigen::MatrixXd ref = lhs.cast<double>() * rhs.cast<double>();
                        for (int sample = 0; sample < 4; ++sample) {
                            const Eigen::Index row = (sample * 719 + worker_idx * 13) % rows_count;
                            const Eigen::Index col = (sample * 911 + iter * 7) % cols_count;
                            const double expected = ref(row, col) + 1.0;
                            if (std::abs(static_cast<double>(out(row, col)) - expected) >
                                1e-3 * std::max(1.0, std::abs(expected))) {
                                ++errors[static_cast<std::size_t>(worker_idx)];
                            }
                        }
                    }
                }
            } catch (...) {
                ++errors[static_cast<std::size_t>(worker_idx)];
            }
        });
    }
    for (std::thread& worker : stress_workers) worker.join();
    for (const int error_count : errors) {
        if (error_count != 0) {
            std::cerr << "Metal scratch eviction stress produced wrong results or threw\n";
            return false;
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

    // 257 has a non-empty bottom block (4 vector buffers); 1 has no bottom block
    // (2 vector buffers), covering both branches of ensure_vector_cache.
    for (const Eigen::Index num_samples : {257, 1}) {
        @autoreleasepool {
            if (!run_cache_recovery_case(ctx, num_samples)) return 1;
        }
    }
    @autoreleasepool {
        id<MTLDevice> device = nil;
        NSArray<id<MTLDevice>>* devices = MTLCopyAllDevices();
        if (devices != nil && [devices count] > 0) {
            device = [devices objectAtIndex:0];
        } else {
            device = MTLCreateSystemDefaultDevice();
        }
        if (device == nil || !run_scratch_cache_limit_case(device)) return 2;
    }
    std::cout << "linalg_metal_cache_test: all checks passed\n";
    return 0;
}
