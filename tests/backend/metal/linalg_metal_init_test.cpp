// Regression for the test-only Metal initialization skip classifier: only an
// explicit "no Metal device is available" runtime_error may produce CTest skip
// code 77; shader/MSL, pipeline, queue and other runtime_error failures and all
// non-runtime_error exceptions must fail with diagnostics and never skip.

#include "backend/metal/metal_test_init.h"
#include "linalg/ExecutionContext.hpp"

#include <functional>
#include <iostream>
#include <new>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace {

class StreamCapture {
  public:
    StreamCapture(std::ostringstream& out_stream, std::ostringstream& err_stream)
        : old_out_(std::cout.rdbuf(out_stream.rdbuf())), old_err_(std::cerr.rdbuf(err_stream.rdbuf())) {
    }

    ~StreamCapture() {
        std::cout.rdbuf(old_out_);
        std::cerr.rdbuf(old_err_);
    }

    StreamCapture(const StreamCapture&) = delete;
    StreamCapture& operator=(const StreamCapture&) = delete;

  private:
    std::streambuf* old_out_ = nullptr;
    std::streambuf* old_err_ = nullptr;
};

template <typename ValueType>
struct ObservedRun {
    ValueType value;
    std::string out_text;
    std::string err_text;
};

template <typename Callable>
auto capture_run(Callable&& callable) {
    using ValueType = std::invoke_result_t<Callable>;
    std::ostringstream out_stream;
    std::ostringstream err_stream;
    ValueType value{};
    {
        StreamCapture capture(out_stream, err_stream);
        value = callable();
    }
    return ObservedRun<ValueType>{value, out_stream.str(), err_stream.str()};
}

bool check(bool condition, const char* label) {
    if (!condition) std::cerr << "Metal init classifier check failed: " << label << '\n';
    return condition;
}

struct ClassifierCase {
    const char* message;
    metal_test::MetalInitOutcome outcome;
    int ctest_exit_code;
    bool subcheck_skips;
};

bool check_runtime_error_cases() {
    const std::vector<ClassifierCase> cases = {
        {"--device metal: no Metal device is available", metal_test::MetalInitOutcome::SkipNoDevice, 77, true},
        {"device_name(metal): no Metal device is available", metal_test::MetalInitOutcome::SkipNoDevice, 77, true},
        {"--device metal: Metal backend requested, but GCTA was built without GCTA_ENABLE_METAL",
         metal_test::MetalInitOutcome::SkipNotBuilt, 1, true},
        {"--device metal: Metal MSL library compilation failed: injected shader error",
         metal_test::MetalInitOutcome::Failed, 1, false},
        {"--device metal: Metal MSL function add_diagonal_scaled is unavailable",
         metal_test::MetalInitOutcome::Failed, 1, false},
        {"--device metal: Metal compute pipeline creation failed: injected pipeline error",
         metal_test::MetalInitOutcome::Failed, 1, false},
        {"--device metal: Metal command queue allocation failed", metal_test::MetalInitOutcome::Failed, 1, false},
        {"--device metal: Metal shared buffer allocation failed", metal_test::MetalInitOutcome::Failed, 1, false},
        {"injected unrelated runtime failure", metal_test::MetalInitOutcome::Failed, 1, false},
        {"--device metal: no Metal device is unavailable", metal_test::MetalInitOutcome::Failed, 1, false},
        {"no Metal device", metal_test::MetalInitOutcome::Failed, 1, false},
    };

    bool ok = true;
    for (const ClassifierCase& item : cases) {
        const metal_test::MetalInitOutcome classified =
            metal_test::classify_metal_runtime_error(std::runtime_error(item.message));
        ok &= check(classified == item.outcome, "classify_metal_runtime_error outcome mismatch");
        ok &= check(metal_test::metal_subcheck_skipped(classified) == item.subcheck_skips,
                    "metal_subcheck_skipped mismatch for classified outcome");

        const auto ctest_run = capture_run([&] {
            return metal_test::run_metal_ctest_init([&] { throw std::runtime_error(item.message); });
        });
        ok &= check(ctest_run.value == item.ctest_exit_code, "run_metal_ctest_init exit code mismatch");

        const auto subcheck_run = capture_run([&] {
            return metal_test::run_metal_subcheck_init([&] { throw std::runtime_error(item.message); });
        });
        ok &= check(subcheck_run.value == item.outcome, "run_metal_subcheck_init outcome mismatch");
        ok &= check(metal_test::metal_subcheck_skipped(subcheck_run.value) == item.subcheck_skips,
                    "sub-check skip policy mismatch");

        if (item.outcome == metal_test::MetalInitOutcome::SkipNoDevice) {
            ok &= check(ctest_run.out_text.find("SKIP:") != std::string::npos &&
                            ctest_run.out_text.find(item.message) != std::string::npos,
                        "no-device skip must print SKIP diagnostic to stdout");
            ok &= check(ctest_run.err_text.empty(), "no-device skip must not print an error diagnostic");
        } else {
            ok &= check(ctest_run.value != 77, "non-no-device runtime_error must never return 77");
            ok &= check(ctest_run.err_text.find(item.message) != std::string::npos,
                        "non-skip CTest outcome must print its diagnostic to stderr");
            ok &= check(ctest_run.out_text.empty() || ctest_run.out_text.find("SKIP:") == std::string::npos,
                        "non-skip CTest outcome must not print SKIP to stdout");
        }

        if (item.subcheck_skips) {
            ok &= check(subcheck_run.out_text.find("SKIP:") != std::string::npos &&
                            subcheck_run.out_text.find(item.message) != std::string::npos,
                        "sub-check availability skip must print SKIP to stdout");
            ok &= check(subcheck_run.err_text.empty(), "sub-check availability skip must not print error");
        } else {
            ok &= check(subcheck_run.err_text.find(item.message) != std::string::npos,
                        "failed sub-check init must print diagnostic to stderr");
            ok &= check(subcheck_run.out_text.find("SKIP:") == std::string::npos,
                        "failed sub-check init must not print SKIP");
        }
    }
    return ok;
}

struct NonStdFailure {
    int code = 7;
};

template <typename ThrowCallable>
bool check_non_runtime_error_not_swallowed(const char* label, ThrowCallable&& throw_body) {
    bool ok = true;
    const auto ctest_run = capture_run([&] { return metal_test::run_metal_ctest_init([&] { throw_body(); }); });
    ok &= check(ctest_run.value == 1 && ctest_run.value != 77, label);
    ok &= check(!ctest_run.err_text.empty(), label);
    ok &= check(ctest_run.out_text.find("SKIP:") == std::string::npos, label);

    const auto subcheck_run =
        capture_run([&] { return metal_test::run_metal_subcheck_init([&] { throw_body(); }); });
    ok &= check(subcheck_run.value == metal_test::MetalInitOutcome::Failed, label);
    ok &= check(!metal_test::metal_subcheck_skipped(subcheck_run.value), label);
    ok &= check(!subcheck_run.err_text.empty(), label);
    ok &= check(subcheck_run.out_text.find("SKIP:") == std::string::npos, label);

    const auto captured = capture_run([&] { return metal_test::run_metal_init([&] { throw_body(); }); });
    ok &= check(captured.value.outcome == metal_test::MetalInitOutcome::Failed && !captured.value.message.empty(), label);
    return ok;
}

bool check_non_runtime_error_cases() {
    bool ok = true;
    ok &= check_non_runtime_error_not_swallowed("std::invalid_argument was skipped or swallowed",
                                                [] { throw std::invalid_argument("device_id out of range"); });
    ok &= check_non_runtime_error_not_swallowed("std::logic_error was skipped or swallowed",
                                                [] { throw std::logic_error("injected logic failure"); });
    ok &= check_non_runtime_error_not_swallowed("std::bad_alloc was skipped or swallowed",
                                                [] { throw std::bad_alloc(); });
    ok &= check_non_runtime_error_not_swallowed("non-std exception was skipped or swallowed",
                                                [] { throw NonStdFailure{}; });
    return ok;
}

bool check_success_and_real_require_backend() {
    bool ok = true;
    int call_count = 0;
    const auto ready_run = capture_run([&] { return metal_test::run_metal_ctest_init([&] { ++call_count; }); });
    ok &= check(ready_run.value == 0 && call_count == 1, "successful init must return 0 and run once");
    ok &= check(ready_run.out_text.empty() && ready_run.err_text.empty(), "successful init must be silent");

    gcta_linalg::ExecutionContext cpu_context;
    ok &= check(metal_test::check_metal_test_subcheck(cpu_context) == metal_test::MetalInitOutcome::Ready,
                "check_metal_test_subcheck must report Ready when require_backend passes");
    ok &= check(metal_test::require_metal_ctest_backend(cpu_context) == 0,
                "require_metal_ctest_backend must return 0 when require_backend passes");

    // Unknown BackendKind makes the real require_backend throw std::invalid_argument on every host.
    gcta_linalg::ExecutionContext invalid_context;
    invalid_context.backend = static_cast<gcta_linalg::BackendKind>(99);
    const auto invalid_init = capture_run([&] { return metal_test::check_metal_test_subcheck(invalid_context); });
    ok &= check(invalid_init.value == metal_test::MetalInitOutcome::Failed &&
                    !metal_test::metal_subcheck_skipped(invalid_init.value),
                "real require_backend std::invalid_argument must not be skipped");
    ok &= check(invalid_init.err_text.find("require_backend: unknown backend") != std::string::npos,
                "real require_backend failure diagnostic must reach stderr");

    const auto invalid_ctest = capture_run([&] { return metal_test::require_metal_ctest_backend(invalid_context); });
    ok &= check(invalid_ctest.value == 1 &&
                    invalid_ctest.err_text.find("require_backend: unknown backend") != std::string::npos,
                "real require_backend non-runtime_error must exit 1 with diagnostics");
    return ok;
}

} // namespace

int main() {
    if (!check_runtime_error_cases()) return 1;
    if (!check_non_runtime_error_cases()) return 2;
    if (!check_success_and_real_require_backend()) return 3;
    std::cout << "linalg_metal_init_test: all checks passed\n";
    return 0;
}
