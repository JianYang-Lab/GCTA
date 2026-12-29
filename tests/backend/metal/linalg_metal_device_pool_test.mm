// Real Metal regression for MetalDevicePool partial-initialization retry and
// operator execution. Two modes run in separate processes because the device
// pool enumerates once and caches its entries:
//
// Default (simulated) mode simulates two device entries through
// gcta_test_metal_pool_devices (MTLCopyAllDevices interposition returning two
// proxy-wrapped physical devices with distinct -name labels) and swizzles
// -[MTLDevice newComputePipelineStateWithFunction:error:] on the real device
// classes on the test thread only. The first initialization must throw at the
// second pipeline; after disarming the failure, a retry must build exactly two
// entries so device_id 0 and 1 select entries 0 and 1 (verified by name) and
// device_id 2 is out of range. MPS operators never run through the proxies:
// Metal/MPS introspection calls Apple-private device family queries that are
// unavailable on Paravirt proxies.
//
// --real-devices leaves the interposition disarmed so MTLCopyAllDevices returns
// the genuine physical devices; device_name must match each physical device
// and GEMM plus folded-diagonal GPU results must match independent CPU values.
// Returns 77 (CTest skip) when the host has no Metal GPU.

#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "linalg/MakeSymmetric.h"
#include "linalg/SymmetricOperator.hpp"

#include <Eigen/Dense>
#include <Foundation/Foundation.h>
#include <Metal/Metal.h>
#include <objc/runtime.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Exported by gcta_test_metal_pool_devices.
extern "C" int metal_pool_probe_init();
extern "C" void metal_pool_probe_set_simulated_count(int count);
extern "C" Class metal_pool_probe_real_device_class(int index);

namespace {

typedef id<MTLComputePipelineState> (*NewPipelineWithFunctionFn)(id, SEL, id<MTLFunction>,
                                                                 NSError**) NS_RETURNS_RETAINED;

struct OriginalPipelineMethod {
    Class device_class_ = Nil;
    IMP implementation_ = nullptr;
};

constexpr std::size_t MAX_SWIZZLED_CLASSES = 2;
OriginalPipelineMethod original_pipeline_methods[MAX_SWIZZLED_CLASSES];
std::size_t original_pipeline_method_count = 0;

thread_local int pipeline_calls_in_round = 0;
thread_local int fail_on_pipeline_call = -1;

id<MTLComputePipelineState> fault_injecting_new_pipeline(id self_obj, SEL cmd, id<MTLFunction> function,
                                                         NSError** error) NS_RETURNS_RETAINED;

id<MTLComputePipelineState> fault_injecting_new_pipeline(id self_obj, SEL cmd, id<MTLFunction> function,
                                                         NSError** error) {
    ++pipeline_calls_in_round;
    if (pipeline_calls_in_round == fail_on_pipeline_call) {
        if (error != nullptr) {
            *error = [NSError errorWithDomain:@"MetalDevicePoolTest"
                                         code:42
                                     userInfo:@{NSLocalizedDescriptionKey : @"injected device pool pipeline failure"}];
        }
        return nil;
    }
    for (std::size_t idx = 0; idx < original_pipeline_method_count; ++idx) {
        if (original_pipeline_methods[idx].device_class_ == [self_obj class]) {
            NewPipelineWithFunctionFn original_fn =
                reinterpret_cast<NewPipelineWithFunctionFn>(original_pipeline_methods[idx].implementation_);
            return original_fn(self_obj, cmd, function, error);
        }
    }
    return nil;
}

struct OwnedMethod {
    Method method_ = nullptr;
    IMP original_imp_ = nullptr;
};

// Swizzles each distinct real device class backing simulated slots 0 and 1 and
// restores every replaced implementation on scope exit (including unwinding).
class PipelineSwizzleGuard {
  public:
    PipelineSwizzleGuard() {
        const SEL selector = @selector(newComputePipelineStateWithFunction:error:);
        for (int index = 0; index < 2; ++index) {
            Class device_class = metal_pool_probe_real_device_class(index);
            if (device_class == Nil || find_original(device_class) != nullptr) continue;
            Method inherited_method = class_getInstanceMethod(device_class, selector);
            if (inherited_method == nullptr ||
                original_pipeline_method_count >= MAX_SWIZZLED_CLASSES) {
                continue;
            }
            const IMP original_imp = method_getImplementation(inherited_method);
            OriginalPipelineMethod& slot = original_pipeline_methods[original_pipeline_method_count++];
            slot.device_class_ = device_class;
            slot.implementation_ = original_imp;
            if (!class_addMethod(device_class, selector, reinterpret_cast<IMP>(&fault_injecting_new_pipeline),
                                 method_getTypeEncoding(inherited_method))) {
                method_setImplementation(class_getInstanceMethod(device_class, selector),
                                         reinterpret_cast<IMP>(&fault_injecting_new_pipeline));
            }
            owned_.push_back(OwnedMethod{class_getInstanceMethod(device_class, selector), original_imp});
        }
    }

    ~PipelineSwizzleGuard() {
        for (const OwnedMethod& item : owned_) {
            method_setImplementation(item.method_, item.original_imp_);
        }
        original_pipeline_method_count = 0;
    }

    PipelineSwizzleGuard(const PipelineSwizzleGuard&) = delete;
    PipelineSwizzleGuard& operator=(const PipelineSwizzleGuard&) = delete;

  private:
    static const IMP* find_original(Class device_class) {
        for (std::size_t idx = 0; idx < original_pipeline_method_count; ++idx) {
            if (original_pipeline_methods[idx].device_class_ == device_class) {
                return &original_pipeline_methods[idx].implementation_;
            }
        }
        return nullptr;
    }

    std::vector<OwnedMethod> owned_;
};

class SimulatedDeviceCountGuard {
  public:
    explicit SimulatedDeviceCountGuard(int count) {
        metal_pool_probe_set_simulated_count(count);
    }
    ~SimulatedDeviceCountGuard() {
        metal_pool_probe_set_simulated_count(0);
    }
    SimulatedDeviceCountGuard(const SimulatedDeviceCountGuard&) = delete;
    SimulatedDeviceCountGuard& operator=(const SimulatedDeviceCountGuard&) = delete;
};

// Disarms fail_on_pipeline_call on scope exit, including exception unwinding.
struct PipelineFailureArmer {
    explicit PipelineFailureArmer(int fail_at) {
        pipeline_calls_in_round = 0;
        fail_on_pipeline_call = fail_at;
    }
    ~PipelineFailureArmer() {
        fail_on_pipeline_call = -1;
    }
    PipelineFailureArmer(const PipelineFailureArmer&) = delete;
    PipelineFailureArmer& operator=(const PipelineFailureArmer&) = delete;
};

bool check(bool condition, const std::string& label) {
    if (!condition) std::cerr << "Metal device pool check failed: " << label << '\n';
    return condition;
}

gcta_linalg::ExecutionContext make_context(int device_id) {
    gcta_linalg::ExecutionContext context;
    context.backend = gcta_linalg::BackendKind::Metal;
    context.device_id = device_id;
    context.num_threads = 1;
    return context;
}

bool throws_runtime_error_with(const std::string& expected_message, const std::function<void()>& callable) {
    try {
        callable();
    } catch (const std::runtime_error& error) {
        if (std::string(error.what()) == expected_message) return true;
        std::cerr << "Unexpected runtime_error message: " << error.what() << " (expected " << expected_message << ")\n";
        return false;
    } catch (const std::exception& error) {
        std::cerr << "Expected runtime_error, caught std::exception: " << error.what() << '\n';
        return false;
    } catch (...) {
        std::cerr << "Expected runtime_error, caught non-standard exception\n";
        return false;
    }
    std::cerr << "Expected runtime_error did not throw: " << expected_message << '\n';
    return false;
}

bool throws_invalid_argument_with(const std::string& expected_message, const std::function<void()>& callable) {
    try {
        callable();
    } catch (const std::invalid_argument& error) {
        if (std::string(error.what()) == expected_message) return true;
        std::cerr << "Unexpected invalid_argument message: " << error.what() << " (expected " << expected_message << ")\n";
        return false;
    } catch (const std::exception& error) {
        std::cerr << "Expected invalid_argument, caught other std::exception: " << error.what() << '\n';
        return false;
    } catch (...) {
        std::cerr << "Expected invalid_argument, caught non-standard exception\n";
        return false;
    }
    std::cerr << "Expected invalid_argument did not throw: " << expected_message << '\n';
    return false;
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

bool check_device_operators(const gcta_linalg::ExecutionContext& context, const std::string& label) {
    const Eigen::Index m_dim = 16;
    const Eigen::Index n_dim = 12;
    const Eigen::Index k_dim = 20;
    const Eigen::MatrixXf mat_a = make_pattern_float(m_dim, k_dim);
    const Eigen::MatrixXf mat_b = make_pattern_float(k_dim, n_dim);
    Eigen::MatrixXf out = Eigen::MatrixXf::Zero(m_dim, n_dim);
    gcta_linalg::gemm(context, gcta_linalg::ConstMatrixView<float>(mat_a.data(), m_dim, k_dim, mat_a.outerStride()),
                      gcta_linalg::ConstMatrixView<float>(mat_b.data(), k_dim, n_dim, mat_b.outerStride()),
                      gcta_linalg::MatrixView<float>(out.data(), m_dim, n_dim, out.outerStride()));
    const Eigen::MatrixXd reference = mat_a.cast<double>() * mat_b.cast<double>();
    const double gemm_err = (out.cast<double>() - reference).norm() / reference.norm();
    if (gemm_err >= 1e-5) std::cerr << label << " GEMM rel_err=" << gemm_err << '\n';
    bool ok = check(gemm_err < 1e-5, label + " GEMM numerical match on real Metal device");

    // Folded apply runs encode_add_diagonal_scaled with the entry's cached
    // add_diag_pso_ pipeline on this device_id's selection.
    const Eigen::Index num_samples = 16;
    const Eigen::Index top_count = num_samples / 2;
    const Eigen::Index bottom_count = num_samples - top_count;
    const Eigen::MatrixXf base = make_pattern_float(num_samples, num_samples);
    const Eigen::MatrixXf sym_base = (base + base.transpose()) * 0.5f;
    Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(top_count, top_count);
    Eigen::MatrixXf cross(bottom_count, top_count);
    Eigen::VectorXf diag = sym_base.diagonal();
    for (Eigen::Index row = 0; row < num_samples; ++row) {
        for (Eigen::Index col = 0; col < row; ++col) {
            const float value = sym_base(row, col);
            if (row < top_count) packed(row, col) = value;
            else if (col < top_count) cross(row - top_count, col) = value;
            else packed(col - top_count, row - top_count) = value;
        }
    }
    const auto op = gcta_linalg::make_symmetric(context, std::move(packed), std::move(cross), std::move(diag));
    const Eigen::MatrixXf rhs = make_pattern_float(num_samples, 5);
    const Eigen::MatrixXf product = op->apply(context, rhs);
    const Eigen::MatrixXd expected = sym_base.cast<double>() * rhs.cast<double>();
    const double folded_err = (product.cast<double>() - expected).norm() / expected.norm();
    if (folded_err >= 1e-5) std::cerr << label << " folded rel_err=" << folded_err << '\n';
    ok = check(folded_err < 1e-5, label + " folded apply (add_diag_pso_) numerical match on real Metal device") && ok;
    return ok;
}

} // namespace

int main(int argc, char** argv) {
    bool real_devices_mode = false;
    for (int idx = 1; idx < argc; ++idx) {
        const std::string arg = argv[idx];
        if (arg == "--real-devices") {
            real_devices_mode = true;
        } else {
            std::cerr << "Unknown argument: " << arg << " (expected --real-devices)\n";
            return 1;
        }
    }

    int real_device_count = 0;
    @autoreleasepool {
        real_device_count = metal_pool_probe_init();
    }
    if (real_device_count <= 0) {
        std::cout << "SKIP: no Metal device is available\n";
        return 77;
    }

    if (real_devices_mode) {
        bool ok = true;
        std::vector<std::string> real_names;
        @autoreleasepool {
            NSArray<id<MTLDevice>>* physical = MTLCopyAllDevices();
            ok = check(physical != nil && static_cast<int>([physical count]) == real_device_count,
                       "simulation-disarmed enumeration returns physical devices") &&
                 ok;
            if (physical != nil) {
                for (id<MTLDevice> device in physical) {
                    NSString* device_name = [device name];
                    const char* utf8 = device_name != nil ? [device_name UTF8String] : nullptr;
                    const std::string label =
                        utf8 != nullptr && utf8[0] != '\0' ? std::string(utf8) : std::string("unknown");
                    ok = check(label.rfind("MetalPoolSimDevice", 0) != 0,
                               "real-device enumeration returns genuine devices, not pool proxies") &&
                         ok;
                    real_names.push_back(label);
                }
            }
        }
        for (int device_id = 0; device_id < static_cast<int>(real_names.size()); ++device_id) {
            const gcta_linalg::ExecutionContext context = make_context(device_id);
            const std::string label = "device_id " + std::to_string(device_id);
            try {
                const std::string observed = gcta_linalg::device_name(context);
                if (observed != real_names[static_cast<std::size_t>(device_id)]) {
                    std::cerr << label << " observed name=" << observed
                              << " expected=" << real_names[static_cast<std::size_t>(device_id)] << '\n';
                }
                ok = check(observed == real_names[static_cast<std::size_t>(device_id)],
                           label + " maps to the matching physical Metal device") &&
                     ok;
                ok = check_device_operators(context, label) && ok;
            } catch (const std::exception& error) {
                std::cerr << "Real Metal check on " << label << " threw: " << error.what() << '\n';
                ok = false;
            }
        }
        if (!ok) return 1;
        for (std::size_t idx = 0; idx < real_names.size(); ++idx) {
            std::cout << "real Metal device " << idx << ": " << real_names[idx] << '\n';
        }
        std::cout << "linalg_metal_device_pool_test: real-device checks passed (" << real_names.size()
                  << " genuine Metal device(s), operators matched CPU oracle)\n";
        return 0;
    }

    bool ok = true;
    std::string observed_proxy_labels;
    {
        SimulatedDeviceCountGuard simulated_guard(2);
        PipelineSwizzleGuard swizzle_guard;

        @autoreleasepool {
            // Sanity: interposer presents two entries on this thread.
            NSArray<id<MTLDevice>>* simulated = MTLCopyAllDevices();
            ok = check(simulated != nil && [simulated count] == 2, "interposer returns 2 simulated entries") && ok;
        }

        const gcta_linalg::ExecutionContext ctx0 = make_context(0);
        const gcta_linalg::ExecutionContext ctx1 = make_context(1);
        const gcta_linalg::ExecutionContext ctx2 = make_context(2);
        const gcta_linalg::ExecutionContext ctx_neg = make_context(-1);

        // Attempt 1: device entry 0's pipeline succeeds (call 1), device entry
        // 1's pipeline fails (call 2).
        {
            PipelineFailureArmer armer(2);
            ok = check(throws_runtime_error_with(
                           "--device metal: Metal compute pipeline creation failed: "
                           "injected device pool pipeline failure",
                           [&] { gcta_linalg::require_backend(ctx0); }),
                       "first initialization surfaces pipeline runtime_error on device entry 1") &&
                 ok;
            ok = check(pipeline_calls_in_round == 2,
                       "first attempt created device 0 pipeline then failed on device 1 pipeline (2 calls)") &&
                 ok;
        }

        // Attempt 2 (retry with failure disarmed, 2 simulated devices still
        // enumerated): must rebuild from scratch and publish exactly 2 entries.
        pipeline_calls_in_round = 0;
        bool retry_threw = false;
        try {
            gcta_linalg::require_backend(ctx0);
        } catch (const std::exception& error) {
            std::cerr << "Retry after pipeline failure threw unexpectedly: " << error.what() << '\n';
            retry_threw = true;
        }
        ok = check(!retry_threw, "retry succeeds after first pipeline failure") && ok;
        ok = check(pipeline_calls_in_round == 2, "retry re-ran full initialization (2 pipeline creations)") && ok;

        // Pool is now initialized: cached lookups create no new pipelines.
        pipeline_calls_in_round = 0;
        std::string name0;
        std::string name1;
        try {
            name0 = gcta_linalg::device_name(ctx0);
            name1 = gcta_linalg::device_name(ctx1);
        } catch (const std::exception& error) {
            std::cerr << "device_name for device_id 0 or 1 threw: " << error.what() << '\n';
            ok = false;
        }
        observed_proxy_labels = name0 + ", " + name1;
        if (name0 != "MetalPoolSimDevice-0") std::cerr << "Observed name0=" << name0 << '\n';
        if (name1 != "MetalPoolSimDevice-1") std::cerr << "Observed name1=" << name1 << '\n';
        ok = check(name0 == "MetalPoolSimDevice-0", "device_id 0 maps to simulated entry 0") && ok;
        ok = check(name1 == "MetalPoolSimDevice-1", "device_id 1 maps to simulated entry 1 (no duplicate prefix)") && ok;
        ok = check(pipeline_calls_in_round == 0, "post-retry lookups reuse cached pool without re-initializing") && ok;

        ok = check(throws_invalid_argument_with(
                       "device_name(metal): context.device_id 2 is out of range (available devices: 2)",
                       [&] { (void)gcta_linalg::device_name(ctx2); }),
                   "device_id 2 is out of range with 2 available devices via device_name") &&
             ok;
        ok = check(throws_invalid_argument_with(
                       "--device metal: context.device_id 2 is out of range (available devices: 2)",
                       [&] { gcta_linalg::require_backend(ctx2); }),
                   "device_id 2 is out of range with 2 available devices via require_backend") &&
             ok;
        ok = check(throws_invalid_argument_with("device_name(metal): context.device_id must not be negative",
                                                [&] { (void)gcta_linalg::device_name(ctx_neg); }),
                   "negative device_id keeps std::invalid_argument error type") &&
             ok;

        // Disarm simulated enumeration: real MTLCopyAllDevices now returns the
        // physical hardware count. The pool must keep its cached 2 entries.
        metal_pool_probe_set_simulated_count(0);
        @autoreleasepool {
            NSArray<id<MTLDevice>>* physical = MTLCopyAllDevices();
            ok = check(physical != nil && static_cast<int>([physical count]) == real_device_count,
                       "disarmed interposer restores physical device enumeration") &&
                 ok;
        }
        try {
            ok = check(gcta_linalg::device_name(ctx0) == "MetalPoolSimDevice-0" &&
                           gcta_linalg::device_name(ctx1) == "MetalPoolSimDevice-1",
                       "cached entries 0/1 stay mapped after simulated enumeration is disarmed") &&
                 ok;
        } catch (const std::exception& error) {
            std::cerr << "Cached device_name threw after disarming simulation: " << error.what() << '\n';
            ok = false;
        }
    }

    if (!ok) return 1;
    std::cout << "linalg_metal_device_pool_test: simulated checks passed (proxy labels: " << observed_proxy_labels
              << "; failed attempt made 2 pipeline attempts before throw, retry built 2 distinct entries)\n";
    return 0;
}
