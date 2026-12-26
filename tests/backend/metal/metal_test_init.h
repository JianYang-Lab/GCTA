#pragma once

// Test-only classification of Metal backend initialization outcomes.
// Only MetalBackend's explicit "no Metal device is available" message may skip
// a Metal-only CTest binary (exit code 77); MSL, pipeline, queue and other
// initialization failures must fail with diagnostics. Cross-platform tests
// with an optional Metal sub-check may also skip that sub-check when GCTA was
// built without Metal, never with exit code 77.

#include "linalg/ExecutionContext.hpp"

#include <exception>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace metal_test {

inline constexpr char NO_METAL_DEVICE_MESSAGE[] = "no Metal device is available";
inline constexpr char METAL_BACKEND_DISABLED_MESSAGE[] =
    "Metal backend requested, but GCTA was built without GCTA_ENABLE_METAL";
inline constexpr int CTEST_SKIP_EXIT_CODE = 77;

enum class MetalInitOutcome {
    Ready,
    SkipNoDevice,
    SkipNotBuilt,
    Failed,
};

struct MetalInitResult {
    MetalInitOutcome outcome = MetalInitOutcome::Ready;
    std::string message;
};

// Pure message classification for runtime_error exceptions from Metal init.
inline MetalInitOutcome classify_metal_runtime_error(const std::runtime_error& error) {
    const std::string message(error.what());
    if (message.find(NO_METAL_DEVICE_MESSAGE) != std::string::npos) {
        return MetalInitOutcome::SkipNoDevice;
    }
    if (message.find(METAL_BACKEND_DISABLED_MESSAGE) != std::string::npos) {
        return MetalInitOutcome::SkipNotBuilt;
    }
    return MetalInitOutcome::Failed;
}

// Captures an initialization callable's outcome without printing or swallowing
// any exception into a skip: non-runtime_error exceptions become Failed with a
// diagnostic message rather than propagating or returning Ready.
template <typename InitCallable>
MetalInitResult run_metal_init(InitCallable&& init) {
    try {
        std::forward<InitCallable>(init)();
        return {};
    } catch (const std::runtime_error& error) {
        return {classify_metal_runtime_error(error), error.what()};
    } catch (const std::exception& error) {
        return {MetalInitOutcome::Failed, std::string("non-runtime_error exception: ") + error.what()};
    } catch (...) {
        return {MetalInitOutcome::Failed, "unknown non-runtime_error exception"};
    }
}

// Availability skips allowed to omit only an optional Metal sub-check inside a
// cross-platform test; Failed must propagate as a test failure.
inline bool metal_subcheck_skipped(MetalInitOutcome outcome) {
    return outcome == MetalInitOutcome::SkipNoDevice || outcome == MetalInitOutcome::SkipNotBuilt;
}

// Policy for Metal-only CTest binaries with SKIP_RETURN_CODE 77: returns 0 to
// run the test body, 77 only on SkipNoDevice, and 1 with a stderr diagnostic on
// everything else (including a Metal-disabled stub linked into such a binary).
inline int metal_ctest_init_exit_code(const MetalInitResult& result) {
    switch (result.outcome) {
    case MetalInitOutcome::Ready:
        return 0;
    case MetalInitOutcome::SkipNoDevice:
        std::cout << "SKIP: " << result.message << '\n';
        return CTEST_SKIP_EXIT_CODE;
    case MetalInitOutcome::SkipNotBuilt:
        std::cerr << "Metal-only test cannot run on a Metal-disabled build (refusing to skip): " << result.message
                  << '\n';
        return 1;
    case MetalInitOutcome::Failed:
        std::cerr << "Metal backend initialization failed (refusing to skip): " << result.message << '\n';
        return 1;
    }
    return 1;
}

template <typename InitCallable>
int run_metal_ctest_init(InitCallable&& init) {
    return metal_ctest_init_exit_code(run_metal_init(std::forward<InitCallable>(init)));
}

inline int require_metal_ctest_backend(const gcta_linalg::ExecutionContext& context) {
    return run_metal_ctest_init([&context] { gcta_linalg::require_backend(context); });
}

// Policy for optional Metal sub-checks inside cross-platform tests: returns the
// outcome after reporting it; callers check metal_subcheck_skipped() to skip
// and treat any non-Ready non-skip outcome (Failed) as a test failure.
inline MetalInitOutcome report_metal_subcheck_init(const MetalInitResult& result) {
    switch (result.outcome) {
    case MetalInitOutcome::Ready:
        break;
    case MetalInitOutcome::SkipNoDevice:
    case MetalInitOutcome::SkipNotBuilt:
        std::cout << "SKIP: " << result.message << '\n';
        break;
    case MetalInitOutcome::Failed:
        std::cerr << "Metal backend initialization failed (refusing to skip): " << result.message << '\n';
        break;
    }
    return result.outcome;
}

template <typename InitCallable>
MetalInitOutcome run_metal_subcheck_init(InitCallable&& init) {
    return report_metal_subcheck_init(run_metal_init(std::forward<InitCallable>(init)));
}

inline MetalInitOutcome check_metal_test_subcheck(const gcta_linalg::ExecutionContext& context) {
    return run_metal_subcheck_init([&context] { gcta_linalg::require_backend(context); });
}

} // namespace metal_test
