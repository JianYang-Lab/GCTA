#pragma once

#include <Foundation/Foundation.h>
#include <Metal/Metal.h>
#include <MetalPerformanceShaders/MetalPerformanceShaders.h>

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

namespace gcta_linalg {
namespace metal {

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
