#pragma once

#include <Foundation/Foundation.h>
#include <Metal/Metal.h>
#include <MetalPerformanceShaders/MetalPerformanceShaders.h>

#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>

namespace gcta_linalg {
namespace metal {

// Strictly parses a GCTA_METAL_BUDGET_BYTES override: ASCII decimal digits only
// and a positive value representable in both unsigned long long and size_t.
// Validate syntax before strtoull so signs and whitespace cannot wrap to a huge
// budget, and format errors take precedence over conversion range errors.
inline std::size_t parse_working_set_budget_bytes(const char* text) {
    if (text == nullptr || *text == '\0') {
        throw std::invalid_argument("GCTA_METAL_BUDGET_BYTES must be a positive decimal integer");
    }
    for (const char* cursor = text; *cursor != '\0'; ++cursor) {
        if (*cursor < '0' || *cursor > '9') {
            throw std::invalid_argument("GCTA_METAL_BUDGET_BYTES must be a positive decimal integer");
        }
    }

    errno = 0;
    char* parse_end = nullptr;
    const unsigned long long parsed = std::strtoull(text, &parse_end, 10);
    if (errno == ERANGE) {
        throw std::overflow_error("GCTA_METAL_BUDGET_BYTES exceeds the unsigned long long range");
    }
    if (parse_end == text || *parse_end != '\0' || parsed == 0) {
        throw std::invalid_argument("GCTA_METAL_BUDGET_BYTES must be a positive decimal integer");
    }
    if (parsed > static_cast<unsigned long long>(std::numeric_limits<std::size_t>::max())) {
        throw std::overflow_error("GCTA_METAL_BUDGET_BYTES exceeds the std::size_t range");
    }
    return static_cast<std::size_t>(parsed);
}

inline id<MTLCommandBuffer> make_command_buffer(id<MTLCommandQueue> queue, const char* operation) {
    id<MTLCommandBuffer> command_buffer = [queue commandBuffer];
    if (command_buffer == nil) {
        throw std::runtime_error(std::string(operation) + ": Metal command buffer allocation failed");
    }
    return command_buffer;
}

inline void require_mps_matrix(MPSMatrix* matrix, const char* operation) {
    if (matrix == nil) {
        throw std::runtime_error(std::string(operation) + ": Metal matrix allocation failed");
    }
}

inline void require_mps_matrix_multiplication(MPSMatrixMultiplication* multiplication, const char* operation) {
    if (multiplication == nil) {
        throw std::runtime_error(std::string(operation) + ": Metal matrix multiplication allocation failed");
    }
}

inline void wait_and_check(id<MTLCommandBuffer> command_buffer, const char* operation) {
    if (command_buffer == nil) {
        throw std::runtime_error(std::string(operation) + ": Metal command buffer is unavailable");
    }
    [command_buffer waitUntilCompleted];
    const MTLCommandBufferStatus status = [command_buffer status];
    if (status == MTLCommandBufferStatusError) {
        NSError* error = [command_buffer error];
        const char* detail = error != nil ? [[error localizedDescription] UTF8String] : "unknown Metal error";
        throw std::runtime_error(std::string(operation) + ": Metal command buffer failed: " + detail);
    }
    if (status != MTLCommandBufferStatusCompleted) {
        throw std::runtime_error(std::string(operation) + ": Metal command buffer did not complete (status " +
                                 std::to_string(static_cast<unsigned long long>(status)) + ")");
    }
}

inline void commit_and_wait(id<MTLCommandBuffer> command_buffer, const char* operation) {
    if (command_buffer == nil) {
        throw std::runtime_error(std::string(operation) + ": Metal command buffer is unavailable");
    }
    [command_buffer commit];
    wait_and_check(command_buffer, operation);
}

inline uint32_t narrow_shader_uint(NSUInteger value, const char* name) {
    if (value > static_cast<NSUInteger>(std::numeric_limits<uint32_t>::max())) {
        throw std::overflow_error(std::string("DeviceFolded(metal): ") + name + " exceeds the 32-bit shader index range");
    }
    return static_cast<uint32_t>(value);
}

inline void encode_add_diagonal_scaled(id<MTLCommandBuffer> command_buffer, id<MTLComputePipelineState> pipeline,
                                       id<MTLBuffer> y_buf, id<MTLBuffer> x_buf, id<MTLBuffer> diag_buf,
                                       NSUInteger diag_offset, NSUInteger rows, NSUInteger cols, NSUInteger stride) {
    // Reject before requesting an encoder so invalid geometry neither narrows
    // silently nor partially encodes work onto command_buffer.
    const uint32_t row_count = narrow_shader_uint(rows, "rows");
    const uint32_t col_count = narrow_shader_uint(cols, "cols");
    const uint32_t row_stride = narrow_shader_uint(stride, "stride");
    // Kernel computes idx = gid.y * stride + gid.x in 32-bit uint for
    // 0 <= gid.x < rows and 0 <= gid.y < cols; its largest index cannot
    // overflow uint64_t once each of rows, cols, stride fits in uint32_t.
    if (rows != 0 && cols != 0) {
        const uint64_t max_index = static_cast<uint64_t>(cols - 1) * static_cast<uint64_t>(stride) +
                                   static_cast<uint64_t>(rows - 1);
        if (max_index > static_cast<uint64_t>(std::numeric_limits<uint32_t>::max())) {
            throw std::overflow_error(
                "DeviceFolded(metal): add_diagonal_scaled linear index exceeds the 32-bit shader range");
        }
    }
    id<MTLComputeCommandEncoder> encoder = [command_buffer computeCommandEncoder];
    [encoder setComputePipelineState:pipeline];
    [encoder setBuffer:y_buf offset:0 atIndex:0];
    [encoder setBuffer:x_buf offset:0 atIndex:1];
    [encoder setBuffer:diag_buf offset:diag_offset atIndex:2];
    [encoder setBytes:&row_count length:sizeof(row_count) atIndex:3];
    [encoder setBytes:&col_count length:sizeof(col_count) atIndex:4];
    [encoder setBytes:&row_stride length:sizeof(row_stride) atIndex:5];
    [encoder dispatchThreads:MTLSizeMake(rows, cols, 1) threadsPerThreadgroup:MTLSizeMake(16, 16, 1)];
    [encoder endEncoding];
}

} // namespace metal
} // namespace gcta_linalg
