#include "MetalRuntime.h"

#include <Foundation/Foundation.h>
#include <Metal/Metal.h>

#include <cerrno>
#include <cstddef>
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

bool throws_invalid_argument(const std::function<void()>& callable) {
    try {
        callable();
    } catch (const std::invalid_argument&) {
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

bool check_budget_valid(const char* text, std::size_t expected, const std::string& label) {
    try {
        const std::size_t actual = gcta_linalg::metal::parse_working_set_budget_bytes(text);
        if (actual != expected) {
            std::cerr << "Budget parse mismatch (" << label << "): expected " << expected << ", got " << actual << '\n';
            return false;
        }
        return true;
    } catch (const std::exception& error) {
        std::cerr << "Valid budget rejected (" << label << "): " << error.what() << '\n';
        return false;
    }
}

bool check_budget_invalid(const char* text, const std::string& label) {
    const bool rejected = throws_invalid_argument([&] {
        (void)gcta_linalg::metal::parse_working_set_budget_bytes(text);
    });
    if (!rejected) std::cerr << "Invalid budget not rejected with invalid_argument (" << label << ")\n";
    return rejected;
}

bool check_budget_overflow(const char* text, const std::string& label) {
    const bool rejected = throws_overflow([&] {
        (void)gcta_linalg::metal::parse_working_set_budget_bytes(text);
    });
    if (!rejected) std::cerr << "Out-of-range budget not rejected with overflow_error (" << label << ")\n";
    return rejected;
}

bool check_working_set_budget_parsing() {
    bool ok = true;
    ok = check_budget_valid("1", 1, "minimum positive integer") && ok;
    ok = check_budget_valid("16384", 16384, "typical override") && ok;
    ok = check_budget_valid("00016384", 16384, "leading zeros") && ok;

    const std::size_t size_max = std::numeric_limits<std::size_t>::max();
    const std::string size_max_text = std::to_string(size_max);
    ok = check_budget_valid(size_max_text.c_str(), size_max, "size_t max") && ok;

    const unsigned long long ull_max = std::numeric_limits<unsigned long long>::max();
    const unsigned long long size_max_as_ull = static_cast<unsigned long long>(size_max);
    const std::string ull_max_text = std::to_string(ull_max);
    if (ull_max <= size_max_as_ull) {
        ok = check_budget_valid(ull_max_text.c_str(), static_cast<std::size_t>(ull_max), "ULLONG_MAX") && ok;
    } else {
        const std::string size_overflow_text = std::to_string(size_max_as_ull + 1);
        ok = check_budget_overflow(ull_max_text.c_str(), "ULLONG_MAX exceeds size_t") && ok;
        ok = check_budget_overflow(size_overflow_text.c_str(), "size_t max + 1") && ok;
    }

    ok = check_budget_overflow("18446744073709551616", "ULLONG_MAX + 1") && ok;
    ok = check_budget_overflow("340282366920938463463374607431768211456", "2^128") && ok;
    ok = check_budget_overflow("99999999999999999999999999999999999999999999999999999999", "very long decimal overflow") && ok;

    const char* invalid_cases[] = {
        nullptr,
        "",
        " ",
        "   ",
        "\t",
        "\n",
        "0",
        "00",
        "000",
        "-0",
        "-1",
        "-16384",
        "-18446744073709551616",
        "+1",
        "+16384",
        "abc",
        "12abc",
        "0x10",
        "1.5",
        "1e3",
        "1_000",
        "1,000",
        " 1",
        "\t1024",
        "1024abc",
        "1024MiB",
        "1024 ",
        "1024\n",
        "1024\t",
        "18446744073709551615x",
    };
    for (const char* text : invalid_cases) {
        ok = check_budget_invalid(text, text != nullptr ? text : "<null>") && ok;
    }

    const int saved_errno = errno;
    errno = ERANGE;
    bool stale_errno_ignored = false;
    try {
        stale_errno_ignored = gcta_linalg::metal::parse_working_set_budget_bytes("4096") == 4096;
    } catch (...) {
        stale_errno_ignored = false;
    }
    errno = saved_errno;
    ok = check(stale_errno_ignored, "stale ERANGE must not reject a valid budget") && ok;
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
    ok = check_working_set_budget_parsing() && ok;
    if (!ok) return 1;
    std::cout << "metal_runtime_test: all checks passed\n";
    return 0;
}
