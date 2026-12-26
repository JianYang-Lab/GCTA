#include "MetalRuntime.h"

#include <Foundation/Foundation.h>
#include <Metal/Metal.h>

#include <iostream>
#include <stdexcept>
#include <string>

@interface TestCommandBuffer : NSObject {
  @public
    MTLCommandBufferStatus status_;
    NSError* error_;
}
@end

@implementation TestCommandBuffer

- (void)waitUntilCompleted {
}

- (void)commit {
    status_ = MTLCommandBufferStatusCompleted;
}

- (MTLCommandBufferStatus)status {
    return status_;
}

- (NSError*)error {
    return error_;
}

@end

namespace {

template <typename Callable>
bool throws_with(Callable&& callable, const std::string& expected) {
    try {
        callable();
    } catch (const std::runtime_error& error) {
        return std::string(error.what()).find(expected) != std::string::npos;
    }
    return false;
}

bool check(bool condition, const char* label) {
    if (!condition) std::cerr << "Metal runtime check failed: " << label << '\n';
    return condition;
}

} // namespace

int main() {
    bool ok = true;
    @autoreleasepool {
        ok &= check(throws_with([] { gcta_linalg::metal::make_command_buffer(nil, "unit"); },
                                "unit: Metal command buffer allocation failed"),
                    "nil command buffer creation");
        ok &= check(throws_with([] { gcta_linalg::metal::wait_and_check(nil, "unit"); },
                                "unit: Metal command buffer is unavailable"),
                    "nil wait");
        ok &= check(throws_with([] { gcta_linalg::metal::commit_and_wait(nil, "unit"); },
                                "unit: Metal command buffer is unavailable"),
                    "nil commit");
        ok &= check(throws_with([] { gcta_linalg::metal::require_mps_matrix(nil, "unit"); },
                                "unit: Metal matrix allocation failed"),
                    "nil matrix");
        ok &= check(throws_with([] { gcta_linalg::metal::require_mps_matrix_multiplication(nil, "unit"); },
                                "unit: Metal matrix multiplication allocation failed"),
                    "nil matrix multiplication");

        TestCommandBuffer* pending = [[TestCommandBuffer alloc] init];
        pending->status_ = MTLCommandBufferStatusScheduled;
        ok &= check(throws_with(
                        [&] {
                            gcta_linalg::metal::wait_and_check((id<MTLCommandBuffer>)pending, "unit");
                        },
                        "unit: Metal command buffer did not complete (status 3)"),
                    "non-completed command buffer");

        TestCommandBuffer* failed = [[TestCommandBuffer alloc] init];
        failed->status_ = MTLCommandBufferStatusError;
        failed->error_ = [NSError errorWithDomain:@"MetalRuntimeTest"
                                             code:1
                                         userInfo:@{NSLocalizedDescriptionKey : @"injected Metal detail"}];
        ok &= check(throws_with(
                        [&] {
                            gcta_linalg::metal::wait_and_check((id<MTLCommandBuffer>)failed, "unit");
                        },
                        "unit: Metal command buffer failed: injected Metal detail"),
                    "Metal error detail");

        TestCommandBuffer* completed = [[TestCommandBuffer alloc] init];
        completed->status_ = MTLCommandBufferStatusCompleted;
        try {
            gcta_linalg::metal::wait_and_check((id<MTLCommandBuffer>)completed, "unit");
            gcta_linalg::metal::commit_and_wait((id<MTLCommandBuffer>)completed, "unit");
        } catch (const std::exception& error) {
            std::cerr << "Completed command buffer was rejected: " << error.what() << '\n';
            ok = false;
        }
    }
    if (!ok) return 1;
    std::cout << "metal_runtime_test: all checks passed\n";
    return 0;
}
