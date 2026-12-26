// Real Metal regression for GEMM full-size byte-overflow checks versus the
// maxBufferLength check on actual buffer allocations. A test-only
// -[MTLDevice maxBufferLength] getter swizzle armed only on the calling thread
// injects a small single-buffer limit without allocating huge matrices,
// changing production code or adding environment variables. Full GEMM matrices
// exceed the injected limit while tiles fit: the pre-fix full-size check throws
// before tiling, while the fixed backend streams tiles matching a CPU double
// oracle. Also pins maxBufferLength on in-core allocation, full-size
// multiplication overflow rejection, and unswizzled normal paths.
// Returns 77 (CTest skip) when built on a host without an available Metal GPU.

#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "backend/metal/metal_test_init.h"

#include <Eigen/Dense>
#include <Foundation/Foundation.h>
#include <Metal/Metal.h>
#include <MetalPerformanceShaders/MetalPerformanceShaders.h>
#include <objc/runtime.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

// -maxBufferLength is a scalar NSUInteger getter, so the original and
// replacement IMPs share one signature without NS_RETURNS_RETAINED semantics.
typedef NSUInteger (*MaxBufferLengthFn)(id, SEL);

MaxBufferLengthFn original_max_buffer_length_fn = nullptr;

// Thread-local arming keeps worker threads on the real hardware limit; a zero
// limit disarms and forwards straight to the original IMP.
thread_local NSUInteger armed_max_buffer_length = 0;
thread_local NSUInteger injected_max_buffer_length_hits = 0;

NSUInteger max_buffer_length_getter(id self_obj, SEL cmd) {
    if (armed_max_buffer_length > 0) {
        ++injected_max_buffer_length_hits;
        return armed_max_buffer_length;
    }
    return original_max_buffer_length_fn(self_obj, cmd);
}

// Swizzles maxBufferLength on the exact device class backing context.device_id
// 0 and restores the original IMP on scope exit (including unwinding).
class MaxBufferLengthSwizzleGuard {
  public:
    explicit MaxBufferLengthSwizzleGuard(id<MTLDevice> device) {
        Class device_class = [device class];
        const SEL selector = @selector(maxBufferLength);
        Method inherited_method = class_getInstanceMethod(device_class, selector);
        original_imp_ = method_getImplementation(inherited_method);
        original_max_buffer_length_fn = reinterpret_cast<MaxBufferLengthFn>(original_imp_);
        if (!class_addMethod(device_class, selector, reinterpret_cast<IMP>(&max_buffer_length_getter),
                             method_getTypeEncoding(inherited_method))) {
            method_setImplementation(class_getInstanceMethod(device_class, selector),
                                     reinterpret_cast<IMP>(&max_buffer_length_getter));
        }
        own_method_ = class_getInstanceMethod(device_class, selector);
    }

    ~MaxBufferLengthSwizzleGuard() {
        method_setImplementation(own_method_, original_imp_);
        original_max_buffer_length_fn = nullptr;
        armed_max_buffer_length = 0;
    }

    MaxBufferLengthSwizzleGuard(const MaxBufferLengthSwizzleGuard&) = delete;
    MaxBufferLengthSwizzleGuard& operator=(const MaxBufferLengthSwizzleGuard&) = delete;

  private:
    Method own_method_ = nullptr;
    IMP original_imp_ = nullptr;
};

// Disarms the injected maxBufferLength on scope exit, including unwinding.
struct MaxBufferLengthArmer {
    explicit MaxBufferLengthArmer(NSUInteger bytes) {
        armed_max_buffer_length = bytes;
        injected_max_buffer_length_hits = 0;
    }
    ~MaxBufferLengthArmer() {
        armed_max_buffer_length = 0;
        injected_max_buffer_length_hits = 0;
    }
    MaxBufferLengthArmer(const MaxBufferLengthArmer&) = delete;
    MaxBufferLengthArmer& operator=(const MaxBufferLengthArmer&) = delete;
};

// Reuses the existing Metal working-set budget test override and restores any
// previous environment value on scope exit.
class MetalBudgetOverride {
  public:
    explicit MetalBudgetOverride(const char* value) {
        if (const char* existing = std::getenv("GCTA_METAL_BUDGET_BYTES")) {
            has_previous_ = true;
            previous_ = existing;
        }
        setenv("GCTA_METAL_BUDGET_BYTES", value, 1);
    }
    ~MetalBudgetOverride() {
        if (has_previous_) {
            setenv("GCTA_METAL_BUDGET_BYTES", previous_.c_str(), 1);
        } else {
            unsetenv("GCTA_METAL_BUDGET_BYTES");
        }
    }
    MetalBudgetOverride(const MetalBudgetOverride&) = delete;
    MetalBudgetOverride& operator=(const MetalBudgetOverride&) = delete;

  private:
    bool has_previous_ = false;
    std::string previous_;
};

bool check(bool condition, const std::string& label) {
    if (!condition) std::cerr << "Metal GEMM buffer-limit check failed: " << label << '\n';
    return condition;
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

NSUInteger mps_row_bytes(Eigen::Index stored_rows) {
    return [MPSMatrixDescriptor rowBytesForColumns:static_cast<NSUInteger>(stored_rows) dataType:MPSDataTypeFloat32];
}

std::size_t full_matrix_bytes(Eigen::Index stored_rows, Eigen::Index stored_cols) {
    return static_cast<std::size_t>(stored_cols) * static_cast<std::size_t>(mps_row_bytes(stored_rows));
}

bool fits_budget(std::size_t lhs_bytes, std::size_t rhs_bytes, std::size_t out_bytes, std::size_t budget_bytes) {
    return lhs_bytes <= budget_bytes && rhs_bytes <= budget_bytes - lhs_bytes &&
           out_bytes <= budget_bytes - lhs_bytes - rhs_bytes;
}

bool check_gemm_matches_cpu(const gcta_linalg::ExecutionContext& ctx, const Eigen::MatrixXf& mat_a,
                            const Eigen::MatrixXf& mat_b, const Eigen::MatrixXf& mat_c0,
                            gcta_linalg::Transpose trans_a, gcta_linalg::Transpose trans_b, float alpha, float beta,
                            const std::string& label) {
    const Eigen::MatrixXf stored_a = trans_a == gcta_linalg::Transpose::No ? mat_a : mat_a.transpose();
    const Eigen::MatrixXf stored_b = trans_b == gcta_linalg::Transpose::No ? mat_b : mat_b.transpose();
    Eigen::MatrixXf out = mat_c0;
    try {
        gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(stored_a), gcta_linalg::ConstMatrixView<float>(stored_b),
                          gcta_linalg::MatrixView<float>(out), trans_a, trans_b, alpha, beta);
    } catch (const std::exception& error) {
        std::cerr << label << " threw unexpectedly: " << error.what() << '\n';
        return false;
    }
    const Eigen::MatrixXd reference =
        static_cast<double>(alpha) * (mat_a.cast<double>() * mat_b.cast<double>()) +
        static_cast<double>(beta) * mat_c0.cast<double>();
    const double rel_err = (out.cast<double>() - reference).norm() / std::max(1.0, reference.norm());
    if (!(rel_err < 1e-5)) {
        std::cerr << label << " CPU oracle mismatch: rel_err=" << rel_err << '\n';
        return false;
    }
    return true;
}

bool check_tiled_under_buffer_limit(const gcta_linalg::ExecutionContext& ctx, NSUInteger max_buffer_limit,
                                    const char* budget_text, std::size_t budget_bytes) {
    const Eigen::Index m_dim = 128;
    const Eigen::Index n_dim = 96;
    const Eigen::Index k_dim = 112;
    const Eigen::MatrixXf mat_a = make_pattern_float(m_dim, k_dim);
    const Eigen::MatrixXf mat_b = make_pattern_float(k_dim, n_dim);
    const Eigen::MatrixXf mat_c0 = make_pattern_float(m_dim, n_dim);

    MetalBudgetOverride budget(budget_text);
    MaxBufferLengthArmer armer(max_buffer_limit);
    bool ok = true;
    for (const auto trans_a : {gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes}) {
        for (const auto trans_b : {gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes}) {
            const Eigen::MatrixXf stored_a = trans_a == gcta_linalg::Transpose::No ? mat_a : mat_a.transpose();
            const Eigen::MatrixXf stored_b = trans_b == gcta_linalg::Transpose::No ? mat_b : mat_b.transpose();
            const std::size_t lhs_bytes = full_matrix_bytes(stored_a.rows(), stored_a.cols());
            const std::size_t rhs_bytes = full_matrix_bytes(stored_b.rows(), stored_b.cols());
            const std::size_t out_bytes = full_matrix_bytes(m_dim, n_dim);
            // Premise of the regression: every full operand exceeds the single
            // buffer limit, yet fits_in_core is false so only tiling can run.
            ok = check(lhs_bytes > max_buffer_limit && rhs_bytes > max_buffer_limit &&
                           out_bytes > max_buffer_limit,
                       "full GEMM matrices exceed injected maxBufferLength") &&
                 ok;
            ok = check(!fits_budget(lhs_bytes, rhs_bytes, out_bytes, budget_bytes),
                       "budget forces fits_in_core false for injected-limit case") &&
                 ok;
            for (const float beta : {0.0f, 0.5f}) {
                ok = check_gemm_matches_cpu(ctx, mat_a, mat_b, mat_c0, trans_a, trans_b, 1.25f, beta,
                                            "tiled GEMM above maxBufferLength") &&
                     ok;
            }
        }
    }
    ok = check(injected_max_buffer_length_hits > 0,
               "backend queried the injected maxBufferLength during tiled GEMM") &&
         ok;
    return ok;
}

bool check_in_core_respects_buffer_limit(const gcta_linalg::ExecutionContext& ctx, NSUInteger max_buffer_limit) {
    const Eigen::Index m_dim = 128;
    const Eigen::Index n_dim = 96;
    const Eigen::Index k_dim = 112;
    const Eigen::MatrixXf mat_a = make_pattern_float(m_dim, k_dim);
    const Eigen::MatrixXf mat_b = make_pattern_float(k_dim, n_dim);
    Eigen::MatrixXf out = make_pattern_float(m_dim, n_dim);
    const std::size_t budget_bytes = 524288;
    const std::size_t lhs_bytes = full_matrix_bytes(mat_a.rows(), mat_a.cols());
    const std::size_t rhs_bytes = full_matrix_bytes(mat_b.rows(), mat_b.cols());
    const std::size_t out_bytes = full_matrix_bytes(out.rows(), out.cols());

    MetalBudgetOverride budget("524288");
    MaxBufferLengthArmer armer(max_buffer_limit);
    bool ok = check(fits_budget(lhs_bytes, rhs_bytes, out_bytes, budget_bytes) &&
                        lhs_bytes > max_buffer_limit,
                    "premise: fits_in_core is true while a full buffer exceeds injected maxBufferLength");
    try {
        gcta_linalg::gemm(ctx, gcta_linalg::ConstMatrixView<float>(mat_a),
                          gcta_linalg::ConstMatrixView<float>(mat_b), gcta_linalg::MatrixView<float>(out));
        ok = check(false, "in-core GEMM exceeding maxBufferLength must throw") && ok;
    } catch (const std::overflow_error& error) {
        ok = check(false, std::string("in-core maxBufferLength rejection threw overflow_error: ") + error.what()) &&
             ok;
    } catch (const std::runtime_error& error) {
        ok = check(std::string(error.what()) == "gemm(metal): required buffer exceeds Metal maxBufferLength",
                   "in-core maxBufferLength rejection message") &&
             ok;
    }
    ok = check(injected_max_buffer_length_hits > 0,
               "in-core rejection observed the injected maxBufferLength") &&
         ok;
    return ok;
}

bool expect_byte_overflow(const gcta_linalg::ExecutionContext& ctx, gcta_linalg::ConstMatrixView<float> lhs,
                          gcta_linalg::ConstMatrixView<float> rhs, gcta_linalg::MatrixView<float> output,
                          const std::string& label) {
    try {
        gcta_linalg::gemm(ctx, lhs, rhs, output, gcta_linalg::Transpose::No, gcta_linalg::Transpose::No, 1.0f, 0.0f);
    } catch (const std::overflow_error& error) {
        return check(std::string(error.what()) == "gemm(metal): Metal buffer byte size overflow",
                     label + " overflow message");
    } catch (const std::exception& error) {
        std::cerr << label << " threw non-overflow exception: " << error.what() << '\n';
        return false;
    }
    std::cerr << label << " did not throw std::overflow_error\n";
    return false;
}

bool check_full_size_overflow_rejected(const gcta_linalg::ExecutionContext& ctx) {
    // Views borrow a single stack word but are never read: overflow is checked
    // on dimensions before any pack, allocation or buffer-limit check.
    float storage_word = 0.0f;
    const Eigen::Index huge = static_cast<Eigen::Index>(1ULL << 32);
    bool ok = true;

    ok = expect_byte_overflow(
             ctx, gcta_linalg::ConstMatrixView<float>(&storage_word, huge, huge, huge),
             gcta_linalg::ConstMatrixView<float>(&storage_word, huge, 8, huge),
             gcta_linalg::MatrixView<float>(&storage_word, huge, 8, huge), "disarmed lhs full-size overflow") &&
         ok;

    MaxBufferLengthArmer armer(24576);
    ok = expect_byte_overflow(
             ctx, gcta_linalg::ConstMatrixView<float>(&storage_word, huge, huge, huge),
             gcta_linalg::ConstMatrixView<float>(&storage_word, huge, 8, huge),
             gcta_linalg::MatrixView<float>(&storage_word, huge, 8, huge), "armed lhs full-size overflow") &&
         ok;
    // lhs_bytes = huge * 32 = 2^37 does not overflow, so rhs full-size
    // multiplication must still be overflow-checked and throw before the
    // injected maxBufferLength or budget is considered.
    ok = expect_byte_overflow(
             ctx, gcta_linalg::ConstMatrixView<float>(&storage_word, 8, huge, 8),
             gcta_linalg::ConstMatrixView<float>(&storage_word, huge, huge, huge),
             gcta_linalg::MatrixView<float>(&storage_word, 8, huge, 8), "rhs full-size overflow") &&
         ok;
    return ok;
}

bool check_unswizzled_normal_paths(const gcta_linalg::ExecutionContext& ctx) {
    const Eigen::Index m_dim = 128;
    const Eigen::Index n_dim = 96;
    const Eigen::Index k_dim = 112;
    const Eigen::MatrixXf mat_a = make_pattern_float(m_dim, k_dim);
    const Eigen::MatrixXf mat_b = make_pattern_float(k_dim, n_dim);
    const Eigen::MatrixXf mat_c0 = make_pattern_float(m_dim, n_dim);
    bool ok = true;
    for (const char* budget_text : {"524288", "32768"}) {
        MetalBudgetOverride budget(budget_text);
        for (const auto trans_a : {gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes}) {
            for (const auto trans_b : {gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes}) {
                ok = check_gemm_matches_cpu(ctx, mat_a, mat_b, mat_c0, trans_a, trans_b, 1.25f, 0.5f,
                                            "unswizzled normal GEMM") &&
                     ok;
            }
        }
    }
    return ok;
}

} // namespace

int main() {
    gcta_linalg::ExecutionContext ctx;
    ctx.backend = gcta_linalg::BackendKind::Metal;
    ctx.device_id = 0;
    ctx.num_threads = 1;
    if (const int init_exit_code = metal_test::require_metal_ctest_backend(ctx)) return init_exit_code;

    id<MTLDevice> device = nil;
    NSArray<id<MTLDevice>>* devices = MTLCopyAllDevices();
    if (devices != nil && [devices count] > 0) {
        device = [devices objectAtIndex:0];
    } else {
        device = MTLCreateSystemDefaultDevice();
    }
    if (device == nil) {
        std::cout << "SKIP: no Metal device is available\n";
        return 77;
    }

    const NSUInteger real_max_buffer_length = [device maxBufferLength];
    bool ok = true;
    @autoreleasepool {
        {
            MaxBufferLengthSwizzleGuard guard(device);
            ok = check_tiled_under_buffer_limit(ctx, 24576, "32768", 32768) && ok;
            ok = check_tiled_under_buffer_limit(ctx, 24576, "81920", 81920) && ok;
            ok = check_in_core_respects_buffer_limit(ctx, 24576) && ok;
            ok = check_full_size_overflow_rejected(ctx) && ok;
        }
        ok = check([device maxBufferLength] == real_max_buffer_length,
                   "unswizzled device maxBufferLength restored") &&
             ok;
        ok = check_unswizzled_normal_paths(ctx) && ok;
    }

    if (!ok) return 1;
    std::cout << "linalg_metal_gemm_limits_test: all checks passed\n";
    return 0;
}
