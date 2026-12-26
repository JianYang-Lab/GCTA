#pragma once

#include <Foundation/Foundation.h>
#include <Metal/Metal.h>
#include <MetalPerformanceShaders/MetalPerformanceShaders.h>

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

} // namespace metal
} // namespace gcta_linalg
