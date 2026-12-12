#include "BackendHooks.h"

#include <Foundation/Foundation.h>
#include <Metal/Metal.h>
#include <MetalPerformanceShaders/MetalPerformanceShaders.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace gcta_linalg {
namespace metal {
namespace {

struct MetalDeviceEntry {
    id<MTLDevice> device_ = nil;
    id<MTLCommandQueue> queue_ = nil;
};

struct MetalDevicePool {
    std::mutex mutex_;
    bool initialized_ = false;
    std::vector<MetalDeviceEntry> entries_;

    MetalDeviceEntry select(const ExecutionContext& context, const char* operation) {
        if (context.num_threads < 0) {
            throw std::invalid_argument(std::string(operation) + ": context.num_threads must not be negative");
        }
        if (context.device_id < 0) {
            throw std::invalid_argument(std::string(operation) + ": context.device_id must not be negative");
        }
        std::lock_guard<std::mutex> lock(mutex_);
        if (!initialized_) {
            @autoreleasepool {
                NSArray<id<MTLDevice>>* devices = MTLCopyAllDevices();
                if (devices != nil && [devices count] > 0) {
                    for (id<MTLDevice> dev in devices) {
                        id<MTLCommandQueue> queue = [dev newCommandQueue];
                        if (queue != nil) {
                            entries_.push_back(MetalDeviceEntry{dev, queue});
                        }
                    }
                } else {
                    id<MTLDevice> fallback = MTLCreateSystemDefaultDevice();
                    if (fallback != nil) {
                        id<MTLCommandQueue> queue = [fallback newCommandQueue];
                        if (queue != nil) {
                            entries_.push_back(MetalDeviceEntry{fallback, queue});
                        }
                    }
                }
            }
            initialized_ = true;
        }
        if (entries_.empty()) {
            throw std::runtime_error(std::string(operation) + ": no Metal device is available");
        }
        const std::size_t requested = static_cast<std::size_t>(context.device_id);
        if (requested >= entries_.size()) {
            throw std::invalid_argument(std::string(operation) + ": context.device_id " +
                                        std::to_string(context.device_id) + " is out of range (available devices: " +
                                        std::to_string(entries_.size()) + ")");
        }
        return entries_[requested];
    }
};

MetalDevicePool& device_pool() {
    static MetalDevicePool pool;
    return pool;
}

NSUInteger mps_row_bytes(Eigen::Index columns) {
    return [MPSMatrixDescriptor rowBytesForColumns:static_cast<NSUInteger>(columns) dataType:MPSDataTypeFloat32];
}

std::size_t checked_buffer_bytes(NSUInteger rows, NSUInteger row_bytes, id<MTLDevice> device, const char* operation) {
    if (rows == 0 || row_bytes == 0) return 0;
    const std::size_t r_count = static_cast<std::size_t>(rows);
    const std::size_t r_bytes = static_cast<std::size_t>(row_bytes);
    if (r_count > std::numeric_limits<std::size_t>::max() / r_bytes) {
        throw std::overflow_error(std::string(operation) + ": Metal buffer byte size overflow");
    }
    const std::size_t total = r_count * r_bytes;
    if (total > static_cast<std::size_t>([device maxBufferLength])) {
        throw std::runtime_error(std::string(operation) + ": required buffer exceeds Metal maxBufferLength");
    }
    return total;
}

id<MTLBuffer> allocate_shared_buffer(id<MTLDevice> device, std::size_t bytes, const char* operation) {
    id<MTLBuffer> buffer = [device newBufferWithLength:static_cast<NSUInteger>(bytes)
                                               options:MTLResourceStorageModeShared];
    if (buffer == nil) {
        throw std::runtime_error(std::string(operation) + ": Metal shared buffer allocation failed");
    }
    return buffer;
}

void commit_and_wait(id<MTLCommandBuffer> command_buffer, const char* operation) {
    [command_buffer commit];
    [command_buffer waitUntilCompleted];
    if ([command_buffer status] == MTLCommandBufferStatusError) {
        NSError* error = [command_buffer error];
        const char* detail = error != nil ? [[error localizedDescription] UTF8String] : "unknown Metal error";
        throw std::runtime_error(std::string(operation) + ": Metal command buffer failed: " + detail);
    }
}

// Pack a column-major float matrix (mat_rows x mat_cols) into a row-major MPS
// shared buffer (mat_cols rows x mat_rows columns) with MPS-aligned rowBytes.
id<MTLBuffer> pack_colmajor_float(id<MTLDevice> device, ConstMatrixView<float> view, NSUInteger& out_row_bytes,
                                  const char* operation) {
    out_row_bytes = mps_row_bytes(view.rows());
    const std::size_t bytes =
        checked_buffer_bytes(static_cast<NSUInteger>(view.cols()), out_row_bytes, device, operation);
    id<MTLBuffer> buffer = allocate_shared_buffer(device, bytes, operation);
    auto* dst = static_cast<float*>([buffer contents]);
    const std::size_t dst_stride = static_cast<std::size_t>(out_row_bytes) / sizeof(float);
    const std::size_t copy_bytes = static_cast<std::size_t>(view.rows()) * sizeof(float);
    const Eigen::Index num_cols = view.cols();
    const Eigen::Index src_stride = view.outer_stride();
    const float* src = view.data();
    for (Eigen::Index col = 0; col < num_cols; ++col) {
        std::memcpy(dst + static_cast<std::size_t>(col) * dst_stride, src + col * src_stride, copy_bytes);
    }
    return buffer;
}

// Unpack a row-major MPS shared buffer (mat_cols rows x mat_rows columns) back
// into a column-major host view (mat_rows x mat_cols).
void unpack_colmajor_float(id<MTLBuffer> buffer, NSUInteger row_bytes, MatrixView<float> output) {
    const auto* src = static_cast<const float*>([buffer contents]);
    const std::size_t src_stride = static_cast<std::size_t>(row_bytes) / sizeof(float);
    const std::size_t copy_bytes = static_cast<std::size_t>(output.rows()) * sizeof(float);
    const Eigen::Index num_cols = output.cols();
    const Eigen::Index dst_stride = output.outer_stride();
    float* dst = output.data();
    for (Eigen::Index col = 0; col < num_cols; ++col) {
        std::memcpy(dst + col * dst_stride, src + static_cast<std::size_t>(col) * src_stride, copy_bytes);
    }
}

void scale_host_output_float(MatrixView<float> output, float beta) {
    const Eigen::Index num_cols = output.cols();
    const Eigen::Index num_rows = output.rows();
    for (Eigen::Index col = 0; col < num_cols; ++col) {
        float* column = output.data() + col * output.outer_stride();
        if (beta == 0.0f) {
            std::fill(column, column + num_rows, 0.0f);
        } else if (beta != 1.0f) {
            for (Eigen::Index row = 0; row < num_rows; ++row) {
                column[row] *= beta;
            }
        }
    }
}

void scale_lower_triangle_host_float(MatrixView<float> output, float beta) {
    const Eigen::Index order = output.rows();
    for (Eigen::Index col = 0; col < order; ++col) {
        float* column = output.data() + col * output.outer_stride();
        if (beta == 0.0f) {
            std::fill(column + col, column + order, 0.0f);
        } else if (beta != 1.0f) {
            for (Eigen::Index row = col; row < order; ++row) {
                column[row] *= beta;
            }
        }
    }
}

// Persistent Metal/MPS folded symmetric operator for FP32. Materializes the
// symmetric top/bottom diagonal blocks once in Unified Memory so each apply
// encodes at most four large MPSMatrixMultiplication kernels into one command
// buffer and adds the diagonal term directly in shared memory.
class DeviceFoldedMetal final : public SymmetricOperator<float> {
  public:
    DeviceFoldedMetal(const ExecutionContext& context, Eigen::MatrixXf&& packed_triangles,
                      Eigen::MatrixXf&& cross_block, Eigen::VectorXf&& diagonal)
        : device_id_(context.device_id),
          top_count_(packed_triangles.rows()),
          bottom_count_(diagonal.size() - top_count_),
          diagonal_(std::move(diagonal)) {
        if (packed_triangles.rows() != packed_triangles.cols()) {
            throw std::invalid_argument("DeviceFolded(metal): packed_triangles must be square");
        }
        if (bottom_count_ < 0 || bottom_count_ > top_count_) {
            throw std::invalid_argument("DeviceFolded(metal): diagonal length disagrees with packed_triangles");
        }
        if (cross_block.rows() < bottom_count_ || cross_block.cols() < top_count_) {
            throw std::invalid_argument("DeviceFolded(metal): cross_block shape is smaller than the folded split");
        }
        entry_ = device_pool().select(context, "DeviceFolded(metal)");
        if (top_count_ == 0) return;

        @autoreleasepool {
            // Materialize symmetric top block (lower triangle of packed_triangles, zero diagonal).
            top_row_bytes_ = mps_row_bytes(top_count_);
            const std::size_t top_bytes = checked_buffer_bytes(static_cast<NSUInteger>(top_count_), top_row_bytes_,
                                                               entry_.device_, "DeviceFolded(metal)");
            top_buf_ = allocate_shared_buffer(entry_.device_, top_bytes, "DeviceFolded(metal)");
            auto* top_ptr = static_cast<float*>([top_buf_ contents]);
            const std::size_t top_stride = static_cast<std::size_t>(top_row_bytes_) / sizeof(float);
            std::memset(top_ptr, 0, top_bytes);
            for (Eigen::Index col = 0; col < top_count_; ++col) {
                for (Eigen::Index row = col + 1; row < top_count_; ++row) {
                    const float val = packed_triangles(row, col);
                    top_ptr[static_cast<std::size_t>(col) * top_stride + static_cast<std::size_t>(row)] = val;
                    top_ptr[static_cast<std::size_t>(row) * top_stride + static_cast<std::size_t>(col)] = val;
                }
            }

            if (bottom_count_ > 0) {
                // Materialize symmetric bottom block (upper triangle of packed_triangles, zero diagonal).
                bottom_row_bytes_ = mps_row_bytes(bottom_count_);
                const std::size_t bottom_bytes = checked_buffer_bytes(
                    static_cast<NSUInteger>(bottom_count_), bottom_row_bytes_, entry_.device_, "DeviceFolded(metal)");
                bottom_buf_ = allocate_shared_buffer(entry_.device_, bottom_bytes, "DeviceFolded(metal)");
                auto* bottom_ptr = static_cast<float*>([bottom_buf_ contents]);
                const std::size_t bottom_stride = static_cast<std::size_t>(bottom_row_bytes_) / sizeof(float);
                std::memset(bottom_ptr, 0, bottom_bytes);
                for (Eigen::Index col = 0; col < bottom_count_; ++col) {
                    for (Eigen::Index row = 0; row < col; ++row) {
                        const float val = packed_triangles(row, col);
                        bottom_ptr[static_cast<std::size_t>(col) * bottom_stride + static_cast<std::size_t>(row)] = val;
                        bottom_ptr[static_cast<std::size_t>(row) * bottom_stride + static_cast<std::size_t>(col)] = val;
                    }
                }

                // Store cross_block (bottom_count x top_count col-major) as (top_count x bottom_count row-major).
                const ConstMatrixView<float> cross_view(cross_block.data(), bottom_count_, top_count_,
                                                        cross_block.outerStride());
                cross_buf_ = pack_colmajor_float(entry_.device_, cross_view, cross_row_bytes_, "DeviceFolded(metal)");
            }
        }
    }

    Eigen::Index size() const override {
        return diagonal_.size();
    }

  protected:
    Matrix apply_matrix(const Matrix& mat) const override {
        ExecutionContext ctx;
        ctx.backend = BackendKind::Metal;
        ctx.device_id = device_id_;
        return apply_matrix(ctx, mat);
    }

    Matrix apply_matrix(const ExecutionContext& context, const Matrix& mat) const override {
        ExecutionContext op_ctx = context;
        op_ctx.backend = BackendKind::Metal;
        op_ctx.device_id = device_id_;
        const MetalDeviceEntry entry = device_pool().select(op_ctx, "DeviceFolded(metal)");

        const Eigen::Index num_cols = mat.cols();
        Matrix product(mat.rows(), num_cols);
        if (mat.rows() == 0 || num_cols == 0) return product;

        @autoreleasepool {
            const NSUInteger top_vec_rb = mps_row_bytes(top_count_);
            const std::size_t top_vec_bytes =
                checked_buffer_bytes(static_cast<NSUInteger>(num_cols), top_vec_rb, entry.device_, "DeviceFolded(metal)");
            id<MTLBuffer> x_top_buf = allocate_shared_buffer(entry.device_, top_vec_bytes, "DeviceFolded(metal)");
            id<MTLBuffer> y_top_buf = allocate_shared_buffer(entry.device_, top_vec_bytes, "DeviceFolded(metal)");
            const std::size_t top_vec_stride = static_cast<std::size_t>(top_vec_rb) / sizeof(float);
            auto* x_top_ptr = static_cast<float*>([x_top_buf contents]);
            for (Eigen::Index col = 0; col < num_cols; ++col) {
                std::memcpy(x_top_ptr + static_cast<std::size_t>(col) * top_vec_stride,
                            mat.data() + col * mat.outerStride(),
                            static_cast<std::size_t>(top_count_) * sizeof(float));
            }

            id<MTLBuffer> x_bot_buf = nil;
            id<MTLBuffer> y_bot_buf = nil;
            NSUInteger bot_vec_rb = 0;
            std::size_t bot_vec_stride = 0;
            if (bottom_count_ > 0) {
                bot_vec_rb = mps_row_bytes(bottom_count_);
                const std::size_t bot_vec_bytes = checked_buffer_bytes(
                    static_cast<NSUInteger>(num_cols), bot_vec_rb, entry.device_, "DeviceFolded(metal)");
                x_bot_buf = allocate_shared_buffer(entry.device_, bot_vec_bytes, "DeviceFolded(metal)");
                y_bot_buf = allocate_shared_buffer(entry.device_, bot_vec_bytes, "DeviceFolded(metal)");
                bot_vec_stride = static_cast<std::size_t>(bot_vec_rb) / sizeof(float);
                auto* x_bot_ptr = static_cast<float*>([x_bot_buf contents]);
                for (Eigen::Index col = 0; col < num_cols; ++col) {
                    std::memcpy(x_bot_ptr + static_cast<std::size_t>(col) * bot_vec_stride,
                                mat.data() + col * mat.outerStride() + top_count_,
                                static_cast<std::size_t>(bottom_count_) * sizeof(float));
                }
            }

            MPSMatrix* mat_top =
                [[MPSMatrix alloc] initWithBuffer:top_buf_
                                       descriptor:[MPSMatrixDescriptor
                                                      matrixDescriptorWithRows:static_cast<NSUInteger>(top_count_)
                                                                       columns:static_cast<NSUInteger>(top_count_)
                                                                      rowBytes:top_row_bytes_
                                                                      dataType:MPSDataTypeFloat32]];
            MPSMatrix* mat_x_top =
                [[MPSMatrix alloc] initWithBuffer:x_top_buf
                                       descriptor:[MPSMatrixDescriptor
                                                      matrixDescriptorWithRows:static_cast<NSUInteger>(num_cols)
                                                                       columns:static_cast<NSUInteger>(top_count_)
                                                                      rowBytes:top_vec_rb
                                                                      dataType:MPSDataTypeFloat32]];
            MPSMatrix* mat_y_top =
                [[MPSMatrix alloc] initWithBuffer:y_top_buf
                                       descriptor:[MPSMatrixDescriptor
                                                      matrixDescriptorWithRows:static_cast<NSUInteger>(num_cols)
                                                                       columns:static_cast<NSUInteger>(top_count_)
                                                                      rowBytes:top_vec_rb
                                                                      dataType:MPSDataTypeFloat32]];

            id<MTLCommandBuffer> cb = [entry.queue_ commandBuffer];
            // Y_top = T * X_top  <=>  Y_top_row = X_top_row * T_row
            MPSMatrixMultiplication* top_diag_mm =
                [[MPSMatrixMultiplication alloc] initWithDevice:entry.device_
                                                  transposeLeft:NO
                                                 transposeRight:NO
                                                     resultRows:static_cast<NSUInteger>(num_cols)
                                                  resultColumns:static_cast<NSUInteger>(top_count_)
                                                interiorColumns:static_cast<NSUInteger>(top_count_)
                                                          alpha:1.0
                                                           beta:0.0];
            [top_diag_mm encodeToCommandBuffer:cb leftMatrix:mat_x_top rightMatrix:mat_top resultMatrix:mat_y_top];

            if (bottom_count_ > 0) {
                MPSMatrix* mat_bot = [[MPSMatrix alloc]
                    initWithBuffer:bottom_buf_
                        descriptor:[MPSMatrixDescriptor
                                       matrixDescriptorWithRows:static_cast<NSUInteger>(bottom_count_)
                                                        columns:static_cast<NSUInteger>(bottom_count_)
                                                       rowBytes:bottom_row_bytes_
                                                       dataType:MPSDataTypeFloat32]];
                MPSMatrix* mat_cross = [[MPSMatrix alloc]
                    initWithBuffer:cross_buf_
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(top_count_)
                                                                         columns:static_cast<NSUInteger>(bottom_count_)
                                                                        rowBytes:cross_row_bytes_
                                                                        dataType:MPSDataTypeFloat32]];
                MPSMatrix* mat_x_bot = [[MPSMatrix alloc]
                    initWithBuffer:x_bot_buf
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(num_cols)
                                                                         columns:static_cast<NSUInteger>(bottom_count_)
                                                                        rowBytes:bot_vec_rb
                                                                        dataType:MPSDataTypeFloat32]];
                MPSMatrix* mat_y_bot = [[MPSMatrix alloc]
                    initWithBuffer:y_bot_buf
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(num_cols)
                                                                         columns:static_cast<NSUInteger>(bottom_count_)
                                                                        rowBytes:bot_vec_rb
                                                                        dataType:MPSDataTypeFloat32]];

                // Y_top += C^T * X_bot  <=>  Y_top_row += X_bot_row * C_row^T
                MPSMatrixMultiplication* top_cross_mm =
                    [[MPSMatrixMultiplication alloc] initWithDevice:entry.device_
                                                      transposeLeft:NO
                                                     transposeRight:YES
                                                         resultRows:static_cast<NSUInteger>(num_cols)
                                                      resultColumns:static_cast<NSUInteger>(top_count_)
                                                    interiorColumns:static_cast<NSUInteger>(bottom_count_)
                                                              alpha:1.0
                                                               beta:1.0];
                [top_cross_mm encodeToCommandBuffer:cb
                                         leftMatrix:mat_x_bot
                                        rightMatrix:mat_cross
                                       resultMatrix:mat_y_top];

                // Y_bot = B * X_bot  <=>  Y_bot_row = X_bot_row * B_row
                MPSMatrixMultiplication* bot_diag_mm =
                    [[MPSMatrixMultiplication alloc] initWithDevice:entry.device_
                                                      transposeLeft:NO
                                                     transposeRight:NO
                                                         resultRows:static_cast<NSUInteger>(num_cols)
                                                      resultColumns:static_cast<NSUInteger>(bottom_count_)
                                                    interiorColumns:static_cast<NSUInteger>(bottom_count_)
                                                              alpha:1.0
                                                               beta:0.0];
                [bot_diag_mm encodeToCommandBuffer:cb leftMatrix:mat_x_bot rightMatrix:mat_bot resultMatrix:mat_y_bot];

                // Y_bot += C * X_top  <=>  Y_bot_row += X_top_row * C_row
                MPSMatrixMultiplication* bot_cross_mm =
                    [[MPSMatrixMultiplication alloc] initWithDevice:entry.device_
                                                      transposeLeft:NO
                                                     transposeRight:NO
                                                         resultRows:static_cast<NSUInteger>(num_cols)
                                                      resultColumns:static_cast<NSUInteger>(bottom_count_)
                                                    interiorColumns:static_cast<NSUInteger>(top_count_)
                                                              alpha:1.0
                                                               beta:1.0];
                [bot_cross_mm encodeToCommandBuffer:cb
                                         leftMatrix:mat_x_top
                                        rightMatrix:mat_cross
                                       resultMatrix:mat_y_bot];
            }

            commit_and_wait(cb, "DeviceFolded(metal)");

            const auto* y_top_ptr = static_cast<const float*>([y_top_buf contents]);
            const auto* y_bot_ptr = bottom_count_ > 0 ? static_cast<const float*>([y_bot_buf contents]) : nullptr;
            for (Eigen::Index col = 0; col < num_cols; ++col) {
                float* dst_col = product.data() + col * product.outerStride();
                const float* src_col = mat.data() + col * mat.outerStride();
                const float* gpu_top = y_top_ptr + static_cast<std::size_t>(col) * top_vec_stride;
                for (Eigen::Index row = 0; row < top_count_; ++row) {
                    dst_col[row] = gpu_top[row] + diagonal_(row) * src_col[row];
                }
                if (bottom_count_ > 0) {
                    const float* gpu_bot = y_bot_ptr + static_cast<std::size_t>(col) * bot_vec_stride;
                    for (Eigen::Index row = 0; row < bottom_count_; ++row) {
                        dst_col[top_count_ + row] = gpu_bot[row] + diagonal_(top_count_ + row) * src_col[top_count_ + row];
                    }
                }
            }
        }
        return product;
    }

  private:
    int device_id_ = 0;
    Eigen::Index top_count_ = 0;
    Eigen::Index bottom_count_ = 0;
    Eigen::VectorXf diagonal_;
    MetalDeviceEntry entry_{};
    id<MTLBuffer> top_buf_ = nil;
    id<MTLBuffer> bottom_buf_ = nil;
    id<MTLBuffer> cross_buf_ = nil;
    NSUInteger top_row_bytes_ = 0;
    NSUInteger bottom_row_bytes_ = 0;
    NSUInteger cross_row_bytes_ = 0;
};

// Persistent FP32 Metal/MPS partitioned GRM accumulator living in Unified
// Memory across marker blocks.
class DevicePartitionedGrmMetal final : public PartitionedGrmAccumulator {
  public:
    DevicePartitionedGrmMetal(const ExecutionContext& context, Eigen::Index part_first, Eigen::Index part_rows)
        : device_id_(context.device_id),
          part_first_(part_first),
          part_rows_(part_rows),
          total_samples_(part_first + part_rows) {
        entry_ = device_pool().select(context, "PartitionedGrmAccumulator(metal)");
        if (part_rows_ == 0 || total_samples_ == 0) return;

        @autoreleasepool {
            grm_row_bytes_ = mps_row_bytes(part_rows_);
            const std::size_t grm_bytes = checked_buffer_bytes(static_cast<NSUInteger>(total_samples_), grm_row_bytes_,
                                                               entry_.device_, "PartitionedGrmAccumulator(metal)");
            grm_buf_ = allocate_shared_buffer(entry_.device_, grm_bytes, "PartitionedGrmAccumulator(metal)");
            std::memset([grm_buf_ contents], 0, grm_bytes);
        }
    }

    void accumulate(ConstMatrixView<double> markers) override {
        if (markers.rows() != total_samples_) {
            throw std::invalid_argument("PartitionedGrmAccumulator(metal): markers rows do not match total_samples");
        }
        if (part_rows_ == 0 || markers.cols() == 0) return;

        const Eigen::Index num_markers = markers.cols();
        @autoreleasepool {
            const NSUInteger part_rb = mps_row_bytes(part_rows_);
            const std::size_t part_bytes = checked_buffer_bytes(static_cast<NSUInteger>(num_markers), part_rb,
                                                                entry_.device_, "PartitionedGrmAccumulator(metal)");
            if (part_buf_ == nil || [part_buf_ length] < part_bytes) {
                part_buf_ = allocate_shared_buffer(entry_.device_, part_bytes, "PartitionedGrmAccumulator(metal)");
            }
            auto* part_dst = static_cast<float*>([part_buf_ contents]);
            const std::size_t part_stride = static_cast<std::size_t>(part_rb) / sizeof(float);
            for (Eigen::Index col = 0; col < num_markers; ++col) {
                const double* src_col = markers.data() + col * markers.outer_stride() + part_first_;
                float* dst_row = part_dst + static_cast<std::size_t>(col) * part_stride;
                for (Eigen::Index row = 0; row < part_rows_; ++row) {
                    dst_row[row] = static_cast<float>(src_col[row]);
                }
            }

            MPSMatrix* mat_part = [[MPSMatrix alloc]
                initWithBuffer:part_buf_
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(num_markers)
                                                                     columns:static_cast<NSUInteger>(part_rows_)
                                                                    rowBytes:part_rb
                                                                    dataType:MPSDataTypeFloat32]];

            id<MTLCommandBuffer> cb = [entry_.queue_ commandBuffer];
            if (part_first_ == 0) {
                MPSMatrix* mat_grm = [[MPSMatrix alloc]
                    initWithBuffer:grm_buf_
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(part_rows_)
                                                                         columns:static_cast<NSUInteger>(part_rows_)
                                                                        rowBytes:grm_row_bytes_
                                                                        dataType:MPSDataTypeFloat32]];
                MPSMatrixMultiplication* mm =
                    [[MPSMatrixMultiplication alloc] initWithDevice:entry_.device_
                                                      transposeLeft:YES
                                                     transposeRight:NO
                                                         resultRows:static_cast<NSUInteger>(part_rows_)
                                                      resultColumns:static_cast<NSUInteger>(part_rows_)
                                                    interiorColumns:static_cast<NSUInteger>(num_markers)
                                                              alpha:1.0
                                                               beta:1.0];
                [mm encodeToCommandBuffer:cb leftMatrix:mat_part rightMatrix:mat_part resultMatrix:mat_grm];
            } else {
                const NSUInteger lead_rb = mps_row_bytes(part_first_);
                const std::size_t lead_bytes = checked_buffer_bytes(static_cast<NSUInteger>(num_markers), lead_rb,
                                                                    entry_.device_, "PartitionedGrmAccumulator(metal)");
                if (lead_buf_ == nil || [lead_buf_ length] < lead_bytes) {
                    lead_buf_ = allocate_shared_buffer(entry_.device_, lead_bytes, "PartitionedGrmAccumulator(metal)");
                }
                auto* lead_dst = static_cast<float*>([lead_buf_ contents]);
                const std::size_t lead_stride = static_cast<std::size_t>(lead_rb) / sizeof(float);
                for (Eigen::Index col = 0; col < num_markers; ++col) {
                    const double* src_col = markers.data() + col * markers.outer_stride();
                    float* dst_row = lead_dst + static_cast<std::size_t>(col) * lead_stride;
                    for (Eigen::Index row = 0; row < part_first_; ++row) {
                        dst_row[row] = static_cast<float>(src_col[row]);
                    }
                }

                MPSMatrix* mat_lead = [[MPSMatrix alloc]
                    initWithBuffer:lead_buf_
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(num_markers)
                                                                         columns:static_cast<NSUInteger>(part_first_)
                                                                        rowBytes:lead_rb
                                                                        dataType:MPSDataTypeFloat32]];
                MPSMatrix* mat_grm_lead = [[MPSMatrix alloc]
                    initWithBuffer:grm_buf_
                            offset:0
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(part_first_)
                                                                         columns:static_cast<NSUInteger>(part_rows_)
                                                                        rowBytes:grm_row_bytes_
                                                                        dataType:MPSDataTypeFloat32]];
                MPSMatrix* mat_grm_diag = [[MPSMatrix alloc]
                    initWithBuffer:grm_buf_
                            offset:static_cast<NSUInteger>(part_first_) * grm_row_bytes_
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(part_rows_)
                                                                         columns:static_cast<NSUInteger>(part_rows_)
                                                                        rowBytes:grm_row_bytes_
                                                                        dataType:MPSDataTypeFloat32]];

                MPSMatrixMultiplication* mm_lead =
                    [[MPSMatrixMultiplication alloc] initWithDevice:entry_.device_
                                                      transposeLeft:YES
                                                     transposeRight:NO
                                                         resultRows:static_cast<NSUInteger>(part_first_)
                                                      resultColumns:static_cast<NSUInteger>(part_rows_)
                                                    interiorColumns:static_cast<NSUInteger>(num_markers)
                                                              alpha:1.0
                                                               beta:1.0];
                [mm_lead encodeToCommandBuffer:cb leftMatrix:mat_lead rightMatrix:mat_part resultMatrix:mat_grm_lead];

                MPSMatrixMultiplication* mm_diag =
                    [[MPSMatrixMultiplication alloc] initWithDevice:entry_.device_
                                                      transposeLeft:YES
                                                     transposeRight:NO
                                                         resultRows:static_cast<NSUInteger>(part_rows_)
                                                      resultColumns:static_cast<NSUInteger>(part_rows_)
                                                    interiorColumns:static_cast<NSUInteger>(num_markers)
                                                              alpha:1.0
                                                               beta:1.0];
                [mm_diag encodeToCommandBuffer:cb leftMatrix:mat_part rightMatrix:mat_part resultMatrix:mat_grm_diag];
            }

            commit_and_wait(cb, "PartitionedGrmAccumulator(metal)");
        }
    }

    void finish(MatrixView<double> host_grm) override {
        if (host_grm.rows() != part_rows_ || host_grm.cols() != total_samples_) {
            throw std::invalid_argument("PartitionedGrmAccumulator(metal): host_grm shape mismatch in finish");
        }
        if (part_rows_ == 0 || total_samples_ == 0) return;

        const auto* src = static_cast<const float*>([grm_buf_ contents]);
        const std::size_t src_stride = static_cast<std::size_t>(grm_row_bytes_) / sizeof(float);
        for (Eigen::Index col = 0; col < total_samples_; ++col) {
            const float* src_row = src + static_cast<std::size_t>(col) * src_stride;
            double* dst_col = host_grm.data() + col * host_grm.outer_stride();
            for (Eigen::Index row = 0; row < part_rows_; ++row) {
                dst_col[row] = static_cast<double>(src_row[row]);
            }
        }
    }

  private:
    int device_id_ = 0;
    Eigen::Index part_first_ = 0;
    Eigen::Index part_rows_ = 0;
    Eigen::Index total_samples_ = 0;
    MetalDeviceEntry entry_{};
    id<MTLBuffer> grm_buf_ = nil;
    id<MTLBuffer> part_buf_ = nil;
    id<MTLBuffer> lead_buf_ = nil;
    NSUInteger grm_row_bytes_ = 0;
};

} // namespace

template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    const ExecutionContext& context,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal) {
    if constexpr (std::is_same<Scalar, float>::value) {
        return std::make_unique<DeviceFoldedMetal>(context, std::move(packed_triangles), std::move(cross_block),
                                                   std::move(diagonal));
    } else {
        throw std::runtime_error(
            "make_symmetric(metal): Metal backend supports FP32 only; double-precision folded operators run on CPU");
    }
}

template <typename Scalar>
void gemm(const ExecutionContext& context, ConstMatrixView<Scalar> lhs, ConstMatrixView<Scalar> rhs,
          MatrixView<Scalar> output, Transpose transpose_lhs, Transpose transpose_rhs, Scalar alpha, Scalar beta) {
    if constexpr (!std::is_same<Scalar, float>::value) {
        (void)context;
        (void)lhs;
        (void)rhs;
        (void)output;
        (void)transpose_lhs;
        (void)transpose_rhs;
        (void)alpha;
        (void)beta;
        throw std::runtime_error("gemm(metal): Metal backend supports FP32 only; double-precision GEMM runs on CPU");
    } else {
        const MetalDeviceEntry entry = device_pool().select(context, "gemm(metal)");
        const bool lhs_transposed = transpose_lhs == Transpose::Yes;
        const bool rhs_transposed = transpose_rhs == Transpose::Yes;
        const Eigen::Index product_rows = lhs_transposed ? lhs.cols() : lhs.rows();
        const Eigen::Index product_cols = rhs_transposed ? rhs.rows() : rhs.cols();
        const Eigen::Index inner_lhs = lhs_transposed ? lhs.rows() : lhs.cols();
        const Eigen::Index inner_rhs = rhs_transposed ? rhs.cols() : rhs.rows();
        if (inner_lhs != inner_rhs) {
            throw std::invalid_argument("gemm(metal): inner dimensions of lhs and rhs disagree");
        }
        if (output.rows() != product_rows || output.cols() != product_cols) {
            throw std::invalid_argument("gemm(metal): output shape does not match the product");
        }
        if (product_rows == 0 || product_cols == 0) return;
        if (inner_lhs == 0) {
            scale_host_output_float(output, beta);
            return;
        }

        @autoreleasepool {
            NSUInteger lhs_rb = 0;
            NSUInteger rhs_rb = 0;
            id<MTLBuffer> lhs_buf = pack_colmajor_float(entry.device_, lhs, lhs_rb, "gemm(metal)");
            id<MTLBuffer> rhs_buf = pack_colmajor_float(entry.device_, rhs, rhs_rb, "gemm(metal)");

            NSUInteger out_rb = mps_row_bytes(product_rows);
            id<MTLBuffer> out_buf = nil;
            if (beta != 0.0f) {
                out_buf = pack_colmajor_float(entry.device_, ConstMatrixView<float>(output), out_rb, "gemm(metal)");
            } else {
                const std::size_t out_bytes =
                    checked_buffer_bytes(static_cast<NSUInteger>(product_cols), out_rb, entry.device_, "gemm(metal)");
                out_buf = allocate_shared_buffer(entry.device_, out_bytes, "gemm(metal)");
            }

            MPSMatrix* mat_lhs = [[MPSMatrix alloc]
                initWithBuffer:lhs_buf
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(lhs.cols())
                                                                     columns:static_cast<NSUInteger>(lhs.rows())
                                                                    rowBytes:lhs_rb
                                                                    dataType:MPSDataTypeFloat32]];
            MPSMatrix* mat_rhs = [[MPSMatrix alloc]
                initWithBuffer:rhs_buf
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(rhs.cols())
                                                                     columns:static_cast<NSUInteger>(rhs.rows())
                                                                    rowBytes:rhs_rb
                                                                    dataType:MPSDataTypeFloat32]];
            MPSMatrix* mat_out = [[MPSMatrix alloc]
                initWithBuffer:out_buf
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(product_cols)
                                                                     columns:static_cast<NSUInteger>(product_rows)
                                                                    rowBytes:out_rb
                                                                    dataType:MPSDataTypeFloat32]];

            // Column-major C = alpha * op(A) * op(B) + beta * C equals
            // row-major C^T = alpha * op(B)^T * op(A)^T + beta * C^T.
            MPSMatrixMultiplication* mm =
                [[MPSMatrixMultiplication alloc] initWithDevice:entry.device_
                                                  transposeLeft:rhs_transposed ? YES : NO
                                                 transposeRight:lhs_transposed ? YES : NO
                                                     resultRows:static_cast<NSUInteger>(product_cols)
                                                  resultColumns:static_cast<NSUInteger>(product_rows)
                                                interiorColumns:static_cast<NSUInteger>(inner_lhs)
                                                          alpha:static_cast<double>(alpha)
                                                           beta:static_cast<double>(beta)];
            id<MTLCommandBuffer> cb = [entry.queue_ commandBuffer];
            [mm encodeToCommandBuffer:cb leftMatrix:mat_rhs rightMatrix:mat_lhs resultMatrix:mat_out];
            commit_and_wait(cb, "gemm(metal)");

            unpack_colmajor_float(out_buf, out_rb, output);
        }
    }
}

template <typename Scalar>
void syrk_lower(const ExecutionContext& context, ConstMatrixView<Scalar> input, MatrixView<Scalar> output, Scalar alpha,
                Scalar beta) {
    if constexpr (!std::is_same<Scalar, float>::value) {
        (void)context;
        (void)input;
        (void)output;
        (void)alpha;
        (void)beta;
        throw std::runtime_error(
            "syrk_lower(metal): Metal backend supports FP32 only; double-precision SYRK runs on CPU");
    } else {
        const MetalDeviceEntry entry = device_pool().select(context, "syrk_lower(metal)");
        const Eigen::Index order = input.rows();
        const Eigen::Index inner = input.cols();
        if (output.rows() != order || output.cols() != order) {
            throw std::invalid_argument("syrk_lower(metal): output must be square with the input's row count");
        }
        if (order == 0) return;
        if (inner == 0) {
            scale_lower_triangle_host_float(output, beta);
            return;
        }

        @autoreleasepool {
            NSUInteger in_rb = 0;
            id<MTLBuffer> in_buf = pack_colmajor_float(entry.device_, input, in_rb, "syrk_lower(metal)");
            const NSUInteger out_rb = mps_row_bytes(order);
            const std::size_t out_bytes =
                checked_buffer_bytes(static_cast<NSUInteger>(order), out_rb, entry.device_, "syrk_lower(metal)");
            id<MTLBuffer> out_buf = allocate_shared_buffer(entry.device_, out_bytes, "syrk_lower(metal)");

            MPSMatrix* mat_in = [[MPSMatrix alloc]
                initWithBuffer:in_buf
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(inner)
                                                                     columns:static_cast<NSUInteger>(order)
                                                                    rowBytes:in_rb
                                                                    dataType:MPSDataTypeFloat32]];
            MPSMatrix* mat_out = [[MPSMatrix alloc]
                initWithBuffer:out_buf
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(order)
                                                                     columns:static_cast<NSUInteger>(order)
                                                                    rowBytes:out_rb
                                                                    dataType:MPSDataTypeFloat32]];

            // Column-major A * A^T equals row-major A_row^T * A_row.
            MPSMatrixMultiplication* mm =
                [[MPSMatrixMultiplication alloc] initWithDevice:entry.device_
                                                  transposeLeft:YES
                                                 transposeRight:NO
                                                     resultRows:static_cast<NSUInteger>(order)
                                                  resultColumns:static_cast<NSUInteger>(order)
                                                interiorColumns:static_cast<NSUInteger>(inner)
                                                          alpha:static_cast<double>(alpha)
                                                           beta:0.0];
            id<MTLCommandBuffer> cb = [entry.queue_ commandBuffer];
            [mm encodeToCommandBuffer:cb leftMatrix:mat_in rightMatrix:mat_in resultMatrix:mat_out];
            commit_and_wait(cb, "syrk_lower(metal)");

            // Scatter only the lower triangle so the strict upper triangle is untouched.
            const auto* src = static_cast<const float*>([out_buf contents]);
            const std::size_t src_stride = static_cast<std::size_t>(out_rb) / sizeof(float);
            for (Eigen::Index col = 0; col < order; ++col) {
                const float* src_col = src + static_cast<std::size_t>(col) * src_stride;
                float* dst_col = output.data() + col * output.outer_stride();
                if (beta == 0.0f) {
                    std::memcpy(dst_col + col, src_col + col, static_cast<std::size_t>(order - col) * sizeof(float));
                } else {
                    for (Eigen::Index row = col; row < order; ++row) {
                        dst_col[row] = beta * dst_col[row] + src_col[row];
                    }
                }
            }
        }
    }
}

std::unique_ptr<PartitionedGrmAccumulator> make_partitioned_grm_accumulator(const ExecutionContext& context,
                                                                            Eigen::Index part_first,
                                                                            Eigen::Index part_rows,
                                                                            MatrixView<double>, bool use_fp64) {
    if (use_fp64) {
        throw std::runtime_error("PartitionedGrmAccumulator(metal): FP64 accumulation is not supported on Metal");
    }
    return std::make_unique<DevicePartitionedGrmMetal>(context, part_first, part_rows);
}

bool cholesky_inverse(const ExecutionContext&, Eigen::MatrixXd&, double&) {
    throw std::runtime_error(
        "cholesky_inverse(metal): Metal backend supports FP32 only; double-precision dense solvers run on CPU");
}

SymmetricEigenResult symmetric_eigen(const ExecutionContext&, const Eigen::MatrixXd&) {
    throw std::runtime_error(
        "symmetric_eigen(metal): Metal backend supports FP32 only; double-precision dense solvers run on CPU");
}

void require_backend(const ExecutionContext& context) {
    (void)device_pool().select(context, "--device metal");
}

void compute_ld_window(const ExecutionContext& context, ConstMatrixView<double> current, ConstMatrixView<double> next,
                       double alpha, const std::vector<uint32_t>& band_sizes, const LdStripConsumer& on_strip) {
    const MetalDeviceEntry entry = device_pool().select(context, "compute_ld_window(metal)");
    const int num_rows = static_cast<int>(current.rows());
    const int num_cur = static_cast<int>(current.cols());
    if (num_rows == 0 || num_cur == 0) return;

    const int num_next = static_cast<int>(next.cols());
    int max_next_need = 0;
    if (num_next > 0) {
        for (int i = 0; i < num_cur; ++i) {
            const uint32_t inside = static_cast<uint32_t>(num_cur - i);
            if (band_sizes[static_cast<std::size_t>(i)] > inside) {
                const uint32_t extra = band_sizes[static_cast<std::size_t>(i)] - inside;
                max_next_need = std::max(max_next_need, static_cast<int>(std::min<uint32_t>(extra, num_next)));
            }
        }
    }

    @autoreleasepool {
        const NSUInteger win_rb = mps_row_bytes(num_rows);
        const std::size_t win_stride = static_cast<std::size_t>(win_rb) / sizeof(float);
        const std::size_t cur_bytes = checked_buffer_bytes(static_cast<NSUInteger>(num_cur), win_rb, entry.device_,
                                                           "compute_ld_window(metal)");
        id<MTLBuffer> cur_buf = allocate_shared_buffer(entry.device_, cur_bytes, "compute_ld_window(metal)");
        auto* cur_dst = static_cast<float*>([cur_buf contents]);
        for (int col = 0; col < num_cur; ++col) {
            const double* src_col = current.data() + static_cast<Eigen::Index>(col) * current.outer_stride();
            float* dst_row = cur_dst + static_cast<std::size_t>(col) * win_stride;
            for (int row = 0; row < num_rows; ++row) {
                dst_row[row] = static_cast<float>(src_col[row]);
            }
        }

        id<MTLBuffer> next_buf = nil;
        if (max_next_need > 0) {
            const std::size_t next_bytes = checked_buffer_bytes(static_cast<NSUInteger>(max_next_need), win_rb,
                                                                entry.device_, "compute_ld_window(metal)");
            next_buf = allocate_shared_buffer(entry.device_, next_bytes, "compute_ld_window(metal)");
            auto* next_dst = static_cast<float*>([next_buf contents]);
            for (int col = 0; col < max_next_need; ++col) {
                const double* src_col = next.data() + static_cast<Eigen::Index>(col) * next.outer_stride();
                float* dst_row = next_dst + static_cast<std::size_t>(col) * win_stride;
                for (int row = 0; row < num_rows; ++row) {
                    dst_row[row] = static_cast<float>(src_col[row]);
                }
            }
        }

        constexpr int STRIP_WIDTH = 512;
        std::vector<float> within_f;
        std::vector<float> cross_f;
        id<MTLBuffer> within_buf = nil;
        id<MTLBuffer> cross_buf = nil;

        for (int row_start = 0; row_start < num_cur; row_start += STRIP_WIDTH) {
            const int block_rows = std::min(STRIP_WIDTH, num_cur - row_start);
            const int stride = num_cur - row_start;
            const NSUInteger within_rb = mps_row_bytes(stride);
            const std::size_t within_bytes = checked_buffer_bytes(static_cast<NSUInteger>(block_rows), within_rb,
                                                                  entry.device_, "compute_ld_window(metal)");
            if (within_buf == nil || [within_buf length] < within_bytes) {
                within_buf = allocate_shared_buffer(entry.device_, within_bytes, "compute_ld_window(metal)");
            }

            int need = 0;
            if (max_next_need > 0) {
                for (int i = row_start; i < row_start + block_rows; ++i) {
                    const uint32_t inside = static_cast<uint32_t>(num_cur - i);
                    if (band_sizes[static_cast<std::size_t>(i)] > inside) {
                        const uint32_t extra = band_sizes[static_cast<std::size_t>(i)] - inside;
                        need = std::max(need, static_cast<int>(std::min<uint32_t>(extra, max_next_need)));
                    }
                }
            }

            NSUInteger cross_rb = 0;
            if (need > 0) {
                cross_rb = mps_row_bytes(need);
                const std::size_t cross_bytes = checked_buffer_bytes(static_cast<NSUInteger>(block_rows), cross_rb,
                                                                     entry.device_, "compute_ld_window(metal)");
                if (cross_buf == nil || [cross_buf length] < cross_bytes) {
                    cross_buf = allocate_shared_buffer(entry.device_, cross_bytes, "compute_ld_window(metal)");
                }
            }

            const NSUInteger strip_offset = static_cast<NSUInteger>(row_start) * win_rb;
            MPSMatrix* mat_strip = [[MPSMatrix alloc]
                initWithBuffer:cur_buf
                        offset:strip_offset
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(block_rows)
                                                                     columns:static_cast<NSUInteger>(num_rows)
                                                                    rowBytes:win_rb
                                                                    dataType:MPSDataTypeFloat32]];
            MPSMatrix* mat_tail = [[MPSMatrix alloc]
                initWithBuffer:cur_buf
                        offset:strip_offset
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(stride)
                                                                     columns:static_cast<NSUInteger>(num_rows)
                                                                    rowBytes:win_rb
                                                                    dataType:MPSDataTypeFloat32]];
            MPSMatrix* mat_within = [[MPSMatrix alloc]
                initWithBuffer:within_buf
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(block_rows)
                                                                     columns:static_cast<NSUInteger>(stride)
                                                                    rowBytes:within_rb
                                                                    dataType:MPSDataTypeFloat32]];

            id<MTLCommandBuffer> cb = [entry.queue_ commandBuffer];
            MPSMatrixMultiplication* within_mm =
                [[MPSMatrixMultiplication alloc] initWithDevice:entry.device_
                                                  transposeLeft:NO
                                                 transposeRight:YES
                                                     resultRows:static_cast<NSUInteger>(block_rows)
                                                  resultColumns:static_cast<NSUInteger>(stride)
                                                interiorColumns:static_cast<NSUInteger>(num_rows)
                                                          alpha:alpha
                                                           beta:0.0];
            [within_mm encodeToCommandBuffer:cb leftMatrix:mat_strip rightMatrix:mat_tail resultMatrix:mat_within];

            if (need > 0) {
                MPSMatrix* mat_next = [[MPSMatrix alloc]
                    initWithBuffer:next_buf
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(need)
                                                                         columns:static_cast<NSUInteger>(num_rows)
                                                                        rowBytes:win_rb
                                                                        dataType:MPSDataTypeFloat32]];
                MPSMatrix* mat_cross = [[MPSMatrix alloc]
                    initWithBuffer:cross_buf
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(block_rows)
                                                                         columns:static_cast<NSUInteger>(need)
                                                                        rowBytes:cross_rb
                                                                        dataType:MPSDataTypeFloat32]];
                MPSMatrixMultiplication* cross_mm =
                    [[MPSMatrixMultiplication alloc] initWithDevice:entry.device_
                                                      transposeLeft:NO
                                                     transposeRight:YES
                                                         resultRows:static_cast<NSUInteger>(block_rows)
                                                      resultColumns:static_cast<NSUInteger>(need)
                                                    interiorColumns:static_cast<NSUInteger>(num_rows)
                                                              alpha:alpha
                                                               beta:0.0];
                [cross_mm encodeToCommandBuffer:cb leftMatrix:mat_strip rightMatrix:mat_next resultMatrix:mat_cross];
            }

            commit_and_wait(cb, "compute_ld_window(metal)");

            within_f.resize(static_cast<std::size_t>(block_rows) * static_cast<std::size_t>(stride));
            const auto* within_src = static_cast<const float*>([within_buf contents]);
            const std::size_t within_src_stride = static_cast<std::size_t>(within_rb) / sizeof(float);
            for (int col = 0; col < block_rows; ++col) {
                std::memcpy(within_f.data() + static_cast<std::size_t>(col) * static_cast<std::size_t>(stride),
                            within_src + static_cast<std::size_t>(col) * within_src_stride,
                            static_cast<std::size_t>(stride) * sizeof(float));
            }

            if (need > 0) {
                cross_f.resize(static_cast<std::size_t>(block_rows) * static_cast<std::size_t>(need));
                const auto* cross_src = static_cast<const float*>([cross_buf contents]);
                const std::size_t cross_src_stride = static_cast<std::size_t>(cross_rb) / sizeof(float);
                for (int col = 0; col < block_rows; ++col) {
                    std::memcpy(cross_f.data() + static_cast<std::size_t>(col) * static_cast<std::size_t>(need),
                                cross_src + static_cast<std::size_t>(col) * cross_src_stride,
                                static_cast<std::size_t>(need) * sizeof(float));
                }
            }
            on_strip(row_start, block_rows, stride, need, within_f.data(), need > 0 ? cross_f.data() : nullptr);
        }
    }
}

template std::unique_ptr<const SymmetricOperator<float>> make_symmetric<float>(
    const ExecutionContext&, Eigen::MatrixXf&&, Eigen::MatrixXf&&, Eigen::VectorXf&&);
template std::unique_ptr<const SymmetricOperator<double>> make_symmetric<double>(
    const ExecutionContext&, Eigen::MatrixXd&&, Eigen::MatrixXd&&, Eigen::VectorXd&&);

template void gemm<float>(const ExecutionContext&, ConstMatrixView<float>, ConstMatrixView<float>, MatrixView<float>,
                          Transpose, Transpose, float, float);
template void gemm<double>(const ExecutionContext&, ConstMatrixView<double>, ConstMatrixView<double>,
                           MatrixView<double>, Transpose, Transpose, double, double);

template void syrk_lower<float>(const ExecutionContext&, ConstMatrixView<float>, MatrixView<float>, float, float);
template void syrk_lower<double>(const ExecutionContext&, ConstMatrixView<double>, MatrixView<double>, double, double);

} // namespace metal
} // namespace gcta_linalg
