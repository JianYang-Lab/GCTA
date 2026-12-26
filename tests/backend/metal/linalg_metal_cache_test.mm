// Real Metal regression for DeviceFoldedMetal's RHS vector cache rebuild:
// normal width switching and retry after injected shared-buffer allocation
// failures. Fault injection swizzles -[MTLDevice newBufferWithLength:options:]
// on this test thread only; production code and environment stay unchanged.
// Returns 77 (CTest skip) when built on a host without an available Metal GPU.

#include "linalg/ExecutionContext.hpp"
#include "linalg/MakeSymmetric.h"
#include "linalg/SymmetricOperator.hpp"

#include <Eigen/Dense>
#include <Foundation/Foundation.h>
#include <Metal/Metal.h>
#include <MetalPerformanceShaders/MetalPerformanceShaders.h>
#include <objc/runtime.h>

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>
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

} // namespace

int main() {
    gcta_linalg::ExecutionContext ctx;
    ctx.backend = gcta_linalg::BackendKind::Metal;
    ctx.device_id = 0;
    try {
        gcta_linalg::require_backend(ctx);
    } catch (const std::runtime_error& error) {
        std::cout << "SKIP: " << error.what() << "\n";
        return 77;
    }

    // 257 has a non-empty bottom block (4 vector buffers); 1 has no bottom block
    // (2 vector buffers), covering both branches of ensure_vector_cache.
    for (const Eigen::Index num_samples : {257, 1}) {
        @autoreleasepool {
            if (!run_cache_recovery_case(ctx, num_samples)) return 1;
        }
    }
    std::cout << "linalg_metal_cache_test: all checks passed\n";
    return 0;
}
