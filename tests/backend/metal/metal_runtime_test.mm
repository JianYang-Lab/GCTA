#include "MetalRuntime.h"

#include <Foundation/Foundation.h>
#include <Metal/Metal.h>

#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

@interface TestComputeCommandEncoder : NSObject {
  @public
    uint32_t words_[8];
    NSUInteger byte_lengths_[8];
    NSUInteger set_buffer_calls_;
    NSUInteger set_bytes_calls_;
    NSUInteger set_pipeline_calls_;
    NSUInteger diag_buffer_offsets_;
    MTLSize dispatch_size_;
    MTLSize group_size_;
    BOOL ended_;
}
@end

@implementation TestComputeCommandEncoder

- (void)setComputePipelineState:(id<MTLComputePipelineState>)pipeline {
    (void)pipeline;
    set_pipeline_calls_ += 1;
}

- (void)setBuffer:(id<MTLBuffer>)buffer offset:(NSUInteger)offset atIndex:(NSUInteger)index {
    (void)buffer;
    set_buffer_calls_ += 1;
    if (index == 2) diag_buffer_offsets_ = offset;
}

- (void)setBytes:(const void*)bytes length:(NSUInteger)length atIndex:(NSUInteger)index {
    set_bytes_calls_ += 1;
    if (index < 8) {
        byte_lengths_[index] = length;
        if (length == sizeof(uint32_t)) std::memcpy(&words_[index], bytes, sizeof(uint32_t));
    }
}

- (void)dispatchThreads:(MTLSize)threadsPerGrid threadsPerThreadgroup:(MTLSize)threadsPerThreadgroup {
    dispatch_size_ = threadsPerGrid;
    group_size_ = threadsPerThreadgroup;
}

- (void)endEncoding {
    ended_ = YES;
}

@end

@interface TestCommandBuffer : NSObject {
  @public
    MTLCommandBufferStatus status_;
    NSError* error_;
    TestComputeCommandEncoder* encoder_;
    NSUInteger encoder_requests_;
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

- (id<MTLComputeCommandEncoder>)computeCommandEncoder {
    encoder_requests_ += 1;
    if (encoder_ == nil) encoder_ = [[TestComputeCommandEncoder alloc] init];
    return (id<MTLComputeCommandEncoder>)encoder_;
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

bool throws_overflow(const std::function<void()>& callable) {
    try {
        callable();
    } catch (const std::overflow_error&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

bool check_shader_overflow_rejected(NSUInteger rows, NSUInteger cols, NSUInteger stride, const std::string& label) {
    TestCommandBuffer* cmd = [[TestCommandBuffer alloc] init];
    const bool rejected = throws_overflow([&] {
        gcta_linalg::metal::encode_add_diagonal_scaled((id<MTLCommandBuffer>)cmd, nil, nil, nil, nil, 0, rows, cols, stride);
    });
    const NSUInteger encoders_requested = cmd->encoder_requests_;
    TestComputeCommandEncoder* enc = cmd->encoder_;
    const bool ok = rejected && encoders_requested == 0 && enc == nil;
    if (!ok) {
        std::cerr << "Shader overflow check failed (" << label << "): rows=" << rows << " cols=" << cols
                  << " stride=" << stride << " caught_overflow=" << rejected << " encoder_requests=" << encoders_requested;
        if (enc != nil) {
            std::cerr << " shader_words=" << enc->words_[3] << "," << enc->words_[4] << "," << enc->words_[5]
                      << " dispatch_width=" << enc->dispatch_size_.width;
        }
        std::cerr << '\n';
    }
    return ok;
}

bool check_shader_valid_encoded(NSUInteger rows, NSUInteger cols, NSUInteger stride, NSUInteger diag_offset) {
    TestCommandBuffer* cmd = [[TestCommandBuffer alloc] init];
    bool threw = false;
    try {
        gcta_linalg::metal::encode_add_diagonal_scaled((id<MTLCommandBuffer>)cmd, nil, nil, nil, nil, diag_offset, rows,
                                                       cols, stride);
    } catch (...) {
        threw = true;
    }
    TestComputeCommandEncoder* enc = cmd->encoder_;
    if (threw || cmd->encoder_requests_ != 1 || enc == nil) {
        std::cerr << "Valid shader encoding rejected or wrong encoder count for rows=" << rows << " cols=" << cols << '\n';
        return false;
    }
    const bool ok = enc->ended_ == YES && enc->set_pipeline_calls_ == 1 && enc->set_buffer_calls_ == 3 &&
                    enc->set_bytes_calls_ == 3 && enc->diag_buffer_offsets_ == diag_offset &&
                    enc->byte_lengths_[3] == sizeof(uint32_t) && enc->byte_lengths_[4] == sizeof(uint32_t) &&
                    enc->byte_lengths_[5] == sizeof(uint32_t) &&
                    enc->words_[3] == static_cast<uint32_t>(rows) &&
                    enc->words_[4] == static_cast<uint32_t>(cols) &&
                    enc->words_[5] == static_cast<uint32_t>(stride) && enc->dispatch_size_.width == rows &&
                    enc->dispatch_size_.height == cols && enc->dispatch_size_.depth == 1 &&
                    enc->group_size_.width == 16 && enc->group_size_.height == 16 && enc->group_size_.depth == 1;
    if (!ok) std::cerr << "Valid shader encoding fields changed for rows=" << rows << " cols=" << cols << '\n';
    return ok;
}

bool check_add_diagonal_shader_geometry() {
    const NSUInteger u32_max = static_cast<NSUInteger>(std::numeric_limits<uint32_t>::max());
    const NSUInteger u32_limit = u32_max + 1; // 2^32, does not fit uint32_t
    bool ok = true;

    // uint32 parameter narrowing (checked through a counting fake command
    // buffer so old code records what it would have encoded).
    ok = check_shader_overflow_rejected(u32_limit, 1, 1, "rows > UINT32_MAX") && ok;
    ok = check_shader_overflow_rejected(1, u32_limit, 1, "cols > UINT32_MAX") && ok;
    ok = check_shader_overflow_rejected(1, 1, u32_limit, "stride > UINT32_MAX") && ok;
    ok = check_shader_overflow_rejected(4, 1, u32_limit + 64, "stride far above UINT32_MAX") && ok;

    // Shader linear index idx = gid.y * stride + gid.x in 32-bit uint overflows
    // even when rows, cols and stride each fit uint32_t.
    ok = check_shader_overflow_rejected(2, 2, u32_max, "max_index = 2^32 at uint32 max stride") && ok;
    ok = check_shader_overflow_rejected(2, 3, static_cast<NSUInteger>(1) << 31, "stride=2^31 index wrap") && ok;
    ok = check_shader_overflow_rejected(2, 65537, 65536, "stride=2^16 cols=2^16+1 index wrap") && ok;

    // Legal uint32 boundaries (including max_index == UINT32_MAX exactly) and
    // normal geometries encode identical constants, offsets and MTLSize.
    ok = check_shader_valid_encoded(3, 5, 16, 128) && ok;
    ok = check_shader_valid_encoded(1, 2, u32_max, 0) && ok;
    ok = check_shader_valid_encoded(u32_max, 1, u32_max, 64) && ok;
    ok = check_shader_valid_encoded(1, u32_max, 1, 0) && ok;
    ok = check_shader_valid_encoded(0, 7, 16, 32) && ok;

    if (!ok) std::cerr << "add_diagonal_scaled host overflow checks failed\n";
    return ok;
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
    ok = check_add_diagonal_shader_geometry() && ok;
    if (!ok) return 1;
    std::cout << "metal_runtime_test: all checks passed\n";
    return 0;
}
