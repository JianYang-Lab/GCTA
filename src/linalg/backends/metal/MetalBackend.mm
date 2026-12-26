#include "BackendHooks.h"
#include "MetalRuntime.h"

#include <vDSP.h>

#include <Foundation/Foundation.h>
#include <Metal/Metal.h>
#include <MetalPerformanceShaders/MetalPerformanceShaders.h>
#include <omp.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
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

// Embedded Metal Shading Language kernel that fuses the diagonal contribution
// of a folded symmetric operator into the MPS matrix product on device, so the
// host never walks the diagonal term after a synchronous download.
NSString* add_diagonal_scaled_msl() {
    return @R"msl(
kernel void add_diagonal_scaled(device float* y [[buffer(0)]], device const float* x [[buffer(1)]], device const float* diag [[buffer(2)]], constant uint& rows [[buffer(3)]], constant uint& cols [[buffer(4)]], constant uint& stride [[buffer(5)]], uint2 gid [[thread_position_in_grid]])
{
    if (gid.x < rows && gid.y < cols) {
        const uint idx = gid.y * stride + gid.x;
        y[idx] += diag[gid.x] * x[idx];
    }
}
)msl";
}

id<MTLComputePipelineState> make_add_diagonal_pipeline(id<MTLDevice> device, const char* operation) {
    NSError* error = nil;
    id<MTLLibrary> library = [device newLibraryWithSource:add_diagonal_scaled_msl() options:nil error:&error];
    if (library == nil) {
        const char* detail = error != nil ? [[error localizedDescription] UTF8String] : "unknown Metal error";
        throw std::runtime_error(std::string(operation) + ": Metal MSL library compilation failed: " + detail);
    }
    id<MTLFunction> function = [library newFunctionWithName:@"add_diagonal_scaled"];
    if (function == nil) {
        throw std::runtime_error(std::string(operation) + ": Metal MSL function add_diagonal_scaled is unavailable");
    }
    error = nil;
    id<MTLComputePipelineState> pipeline = [device newComputePipelineStateWithFunction:function error:&error];
    if (pipeline == nil) {
        const char* detail = error != nil ? [[error localizedDescription] UTF8String] : "unknown Metal error";
        throw std::runtime_error(std::string(operation) + ": Metal compute pipeline creation failed: " + detail);
    }
    return pipeline;
}

struct MetalDeviceEntry {
    id<MTLDevice> device_ = nil;
    id<MTLComputePipelineState> add_diag_pso_ = nil;
};

// A device entry plus the command queue owned by the calling thread: separate
// threads commit to separate FIFO queues so concurrent GPU calls do not
// serialize on one queue's submission lock.
struct MetalDeviceSelection {
    MetalDeviceEntry entry_{};
    id<MTLCommandQueue> queue_ = nil;
};

id<MTLCommandQueue> thread_command_queue(std::size_t device_index, id<MTLDevice> device, const char* operation) {
    struct ThreadQueueState {
        std::vector<__strong id<MTLCommandQueue>> queues_;
    };
    thread_local ThreadQueueState state;
    if (state.queues_.size() <= device_index) {
        state.queues_.resize(device_index + 1, nil);
    }
    __strong id<MTLCommandQueue>& queue = state.queues_[device_index];
    if (queue == nil) {
        queue = [device newCommandQueue];
        if (queue == nil) {
            throw std::runtime_error(std::string(operation) + ": Metal command queue allocation failed");
        }
    }
    return queue;
}

struct MetalDevicePool {
    std::mutex mutex_;
    bool initialized_ = false;
    std::vector<MetalDeviceEntry> entries_;

    MetalDeviceSelection select(const ExecutionContext& context, const char* operation) {
        if (context.num_threads < 0) {
            throw std::invalid_argument(std::string(operation) + ": context.num_threads must not be negative");
        }
        if (context.device_id < 0) {
            throw std::invalid_argument(std::string(operation) + ": context.device_id must not be negative");
        }
        MetalDeviceEntry entry;
        std::size_t requested = 0;
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (!initialized_) {
                // Stage entries locally and publish atomically once every
                // pipeline succeeds: a mid-loop throw leaves entries_ untouched
                // and initialized_ false, so retry never appends to partial state.
                std::vector<MetalDeviceEntry> pending;
                @autoreleasepool {
                    NSArray<id<MTLDevice>>* devices = MTLCopyAllDevices();
                    if (devices != nil && [devices count] > 0) {
                        for (id<MTLDevice> dev in devices) {
                            MetalDeviceEntry candidate;
                            candidate.device_ = dev;
                            candidate.add_diag_pso_ = make_add_diagonal_pipeline(dev, operation);
                            pending.push_back(candidate);
                        }
                    } else {
                        id<MTLDevice> fallback = MTLCreateSystemDefaultDevice();
                        if (fallback != nil) {
                            MetalDeviceEntry candidate;
                            candidate.device_ = fallback;
                            candidate.add_diag_pso_ = make_add_diagonal_pipeline(fallback, operation);
                            pending.push_back(candidate);
                        }
                    }
                }
                entries_.swap(pending);
                initialized_ = true;
            }
            if (entries_.empty()) {
                throw std::runtime_error(std::string(operation) + ": no Metal device is available");
            }
            requested = static_cast<std::size_t>(context.device_id);
            if (requested >= entries_.size()) {
                throw std::invalid_argument(std::string(operation) + ": context.device_id " +
                                            std::to_string(context.device_id) + " is out of range (available devices: " +
                                            std::to_string(entries_.size()) + ")");
            }
            entry = entries_[requested];
        }
        MetalDeviceSelection selection;
        selection.entry_ = entry;
        selection.queue_ = thread_command_queue(requested, entry.device_, operation);
        return selection;
    }
};

MetalDevicePool& device_pool() {
    static MetalDevicePool pool;
    return pool;
}

NSUInteger mps_row_bytes(Eigen::Index columns) {
    return [MPSMatrixDescriptor rowBytesForColumns:static_cast<NSUInteger>(columns) dataType:MPSDataTypeFloat32];
}

std::size_t checked_byte_size(NSUInteger rows, NSUInteger row_bytes, const char* operation) {
    if (rows == 0 || row_bytes == 0) return 0;
    const std::size_t r_count = static_cast<std::size_t>(rows);
    const std::size_t r_bytes = static_cast<std::size_t>(row_bytes);
    if (r_count > std::numeric_limits<std::size_t>::max() / r_bytes) {
        throw std::overflow_error(std::string(operation) + ": Metal buffer byte size overflow");
    }
    return r_count * r_bytes;
}

void check_max_buffer_length(std::size_t bytes, id<MTLDevice> device, const char* operation) {
    if (bytes > static_cast<std::size_t>([device maxBufferLength])) {
        throw std::runtime_error(std::string(operation) + ": required buffer exceeds Metal maxBufferLength");
    }
}

std::size_t checked_buffer_bytes(NSUInteger rows, NSUInteger row_bytes, id<MTLDevice> device, const char* operation) {
    const std::size_t total = checked_byte_size(rows, row_bytes, operation);
    check_max_buffer_length(total, device, operation);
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

// Working-set budget for one operator call. The environment override exists so
// the out-of-core tile loop and the multi-strip LD path are unit-testable on a
// large-memory device without allocating gigabytes.
std::size_t working_set_budget_bytes(id<MTLDevice> device) {
    const char* override_text = std::getenv("GCTA_METAL_BUDGET_BYTES");
    if (override_text != nullptr) {
        return parse_working_set_budget_bytes(override_text);
    }
    const std::size_t recommended = static_cast<std::size_t>([device recommendedMaxWorkingSetSize]);
    return recommended / 4 * 3;
}

// Keep only small scratch buffers alive between calls: a huge transient tile
// would otherwise pin most of the GPU working set for the process lifetime.
std::size_t retained_scratch_limit(id<MTLDevice> device) {
    const std::size_t recommended = static_cast<std::size_t>([device recommendedMaxWorkingSetSize]);
    const std::size_t quarter = recommended / 4;
    const std::size_t cap = static_cast<std::size_t>(256) * 1024 * 1024;
    return std::min(cap, quarter);
}

constexpr int SCRATCH_SLOTS_PER_DEVICE = 16;

struct ScratchSlot {
    int device_id_ = 0;
    std::uint64_t last_used_ = 0;
    id<MTLBuffer> buffer_ = nil;
};

// Reusable shared scratch buffers with one slot per (thread, device_id,
// slot_index) and a process-wide retained-byte cap per device, so idle thread
// pools cannot pin one per-buffer allowance for every slot of every thread.
// Heap-allocated slot entries never move or get deleted, letting each thread
// cache its own slot pointers thread-locally; slot->buffer_ and last_used_ are
// read and written only under mutex_. Callers hold their own strong id<MTLBuffer>
// references to every acquired buffer until GPU work has drained, so evicting
// slot->buffer_ never releases memory still in use by a caller or the GPU.
struct ScratchCacheRegistry {
    std::mutex mutex_;
    std::uint64_t clock_ = 0;
    std::vector<std::unique_ptr<ScratchSlot>> slots_;
    std::vector<std::size_t> retained_bytes_;
};

ScratchCacheRegistry& scratch_registry() {
    static ScratchCacheRegistry registry;
    return registry;
}

std::vector<ScratchSlot*>& thread_scratch_slots() {
    thread_local std::vector<ScratchSlot*> slots;
    return slots;
}

std::size_t total_scratch_cache_limit(id<MTLDevice> device) {
    return 2 * retained_scratch_limit(device);
}

id<MTLBuffer> acquire_cached_scratch(int device_id, id<MTLDevice> device, int slot_index, std::size_t bytes,
                                     const char* operation) {
    const std::size_t tls_index =
        static_cast<std::size_t>(device_id) * SCRATCH_SLOTS_PER_DEVICE + static_cast<std::size_t>(slot_index);
    std::vector<ScratchSlot*>& local_slots = thread_scratch_slots();
    if (local_slots.size() <= tls_index) local_slots.resize(tls_index + 1, nullptr);
    ScratchSlot* slot = local_slots[tls_index];
    ScratchCacheRegistry& registry = scratch_registry();

    {
        std::lock_guard<std::mutex> lock(registry.mutex_);
        if (slot != nullptr && slot->buffer_ != nil &&
            static_cast<std::size_t>([slot->buffer_ length]) >= bytes) {
            slot->last_used_ = ++registry.clock_;
            return slot->buffer_;
        }
    }

    // Allocate outside the mutex so allocation failure leaves cache state and
    // counters untouched and lock hold times stay short.
    id<MTLBuffer> buffer = allocate_shared_buffer(device, bytes, operation);
    {
        std::lock_guard<std::mutex> lock(registry.mutex_);
        if (slot == nullptr) {
            std::unique_ptr<ScratchSlot> owned = std::make_unique<ScratchSlot>();
            owned->device_id_ = device_id;
            slot = owned.get();
            registry.slots_.push_back(std::move(owned));
            local_slots[tls_index] = slot;
        }
        if (registry.retained_bytes_.size() <= static_cast<std::size_t>(device_id)) {
            registry.retained_bytes_.resize(static_cast<std::size_t>(device_id) + 1, 0);
        }
        if (bytes <= retained_scratch_limit(device)) {
            const std::size_t fresh_bytes = static_cast<std::size_t>([buffer length]);
            const std::size_t old_bytes =
                slot->buffer_ != nil ? static_cast<std::size_t>([slot->buffer_ length]) : 0;
            std::size_t& used = registry.retained_bytes_[static_cast<std::size_t>(device_id)];
            used = used - old_bytes + fresh_bytes;
            slot->buffer_ = buffer;
            slot->last_used_ = ++registry.clock_;

            const std::size_t limit = total_scratch_cache_limit(device);
            while (used > limit) {
                ScratchSlot* victim = nullptr;
                for (const std::unique_ptr<ScratchSlot>& candidate : registry.slots_) {
                    if (candidate->device_id_ != device_id || candidate->buffer_ == nil || candidate.get() == slot)
                        continue;
                    if (victim == nullptr || candidate->last_used_ < victim->last_used_) victim = candidate.get();
                }
                if (victim == nullptr) break;
                used -= static_cast<std::size_t>([victim->buffer_ length]);
                victim->buffer_ = nil;
            }
        }
    }
    return buffer;
}

id<MTLBuffer> acquire_scratch(int device_id, id<MTLDevice> device, int slot_index, std::size_t bytes,
                              const char* operation) {
    return acquire_cached_scratch(device_id, device, slot_index, bytes, operation);
}

// ExecutionContext thread contract for host OpenMP loops: positive values pin
// the team to exactly that many threads; 0 keeps the caller's
// omp_get_max_threads default without changing any OpenMP ICV.
int host_thread_count(int num_threads) {
    return num_threads > 0 ? num_threads : omp_get_max_threads();
}

// Pack a column-major float matrix (mat_rows x mat_cols) into a row-major MPS
// shared buffer (mat_cols rows x mat_rows columns) with MPS-aligned rowBytes.
void pack_colmajor_float_into(ConstMatrixView<float> view, id<MTLBuffer> dst_buf, NSUInteger row_bytes,
                              int num_threads) {
    auto* dst = static_cast<float*>([dst_buf contents]);
    const std::size_t dst_stride = static_cast<std::size_t>(row_bytes) / sizeof(float);
    const std::size_t copy_bytes = static_cast<std::size_t>(view.rows()) * sizeof(float);
    const Eigen::Index num_cols = view.cols();
    const Eigen::Index src_stride = view.outer_stride();
    const float* src = view.data();
    const std::size_t total_elems = static_cast<std::size_t>(view.rows()) * static_cast<std::size_t>(view.cols());
    const int team_threads = host_thread_count(num_threads);
    #pragma omp parallel for schedule(static) num_threads(team_threads) if (total_elems >= 65536)
    for (Eigen::Index col = 0; col < num_cols; ++col) {
        std::memcpy(dst + static_cast<std::size_t>(col) * dst_stride, src + col * src_stride, copy_bytes);
    }
}

// Unpack a row-major MPS shared buffer (mat_cols rows x mat_rows columns) back
// into a column-major host view (mat_rows x mat_cols).
void unpack_colmajor_float(id<MTLBuffer> buffer, NSUInteger row_bytes, MatrixView<float> output, int num_threads) {
    const auto* src = static_cast<const float*>([buffer contents]);
    const std::size_t src_stride = static_cast<std::size_t>(row_bytes) / sizeof(float);
    const std::size_t copy_bytes = static_cast<std::size_t>(output.rows()) * sizeof(float);
    const Eigen::Index num_cols = output.cols();
    const Eigen::Index dst_stride = output.outer_stride();
    float* dst = output.data();
    const std::size_t total_elems = static_cast<std::size_t>(output.rows()) * static_cast<std::size_t>(output.cols());
    const int team_threads = host_thread_count(num_threads);
    #pragma omp parallel for schedule(static) num_threads(team_threads) if (total_elems >= 65536)
    for (Eigen::Index col = 0; col < num_cols; ++col) {
        std::memcpy(dst + col * dst_stride, src + static_cast<std::size_t>(col) * src_stride, copy_bytes);
    }
}

// Pack one column-major submatrix into a row-major MPS buffer so the tiled GEMM
// streams a single tile instead of the whole operand.
void pack_submatrix_float_into(ConstMatrixView<float> view, Eigen::Index row_offset, Eigen::Index col_offset,
                               Eigen::Index block_rows, Eigen::Index block_cols, id<MTLBuffer> dst_buf,
                               NSUInteger row_bytes, int num_threads) {
    auto* dst = static_cast<float*>([dst_buf contents]);
    const std::size_t dst_stride = static_cast<std::size_t>(row_bytes) / sizeof(float);
    const std::size_t copy_bytes = static_cast<std::size_t>(block_rows) * sizeof(float);
    const Eigen::Index src_stride = view.outer_stride();
    const float* src = view.data() + col_offset * src_stride + row_offset;
    const std::size_t total_elems = static_cast<std::size_t>(block_rows) * static_cast<std::size_t>(block_cols);
    const int team_threads = host_thread_count(num_threads);
    #pragma omp parallel for schedule(static) num_threads(team_threads) if (total_elems >= 65536)
    for (Eigen::Index col = 0; col < block_cols; ++col) {
        std::memcpy(dst + static_cast<std::size_t>(col) * dst_stride, src + col * src_stride, copy_bytes);
    }
}

void unpack_submatrix_float(id<MTLBuffer> src_buf, NSUInteger row_bytes, MatrixView<float> output,
                            Eigen::Index row_offset, Eigen::Index col_offset, Eigen::Index block_rows,
                            Eigen::Index block_cols, int num_threads) {
    const auto* src = static_cast<const float*>([src_buf contents]);
    const std::size_t src_stride = static_cast<std::size_t>(row_bytes) / sizeof(float);
    const std::size_t copy_bytes = static_cast<std::size_t>(block_rows) * sizeof(float);
    const Eigen::Index dst_stride = output.outer_stride();
    float* dst = output.data() + col_offset * dst_stride + row_offset;
    const std::size_t total_elems = static_cast<std::size_t>(block_rows) * static_cast<std::size_t>(block_cols);
    const int team_threads = host_thread_count(num_threads);
    #pragma omp parallel for schedule(static) num_threads(team_threads) if (total_elems >= 65536)
    for (Eigen::Index col = 0; col < block_cols; ++col) {
        std::memcpy(dst + col * dst_stride, src + static_cast<std::size_t>(col) * src_stride, copy_bytes);
    }
}

// Double -> MPS float upload using vDSP's vectorized conversion per column. The
// destination row stride keeps MPS rowBytes alignment; source remains strided.
void cast_colmajor_double_to_mps_float(const double* src, Eigen::Index rows, Eigen::Index cols,
                                       Eigen::Index src_stride, float* dst, std::size_t dst_stride, int num_threads) {
    const int team_threads = host_thread_count(num_threads);
    #pragma omp parallel for schedule(static) num_threads(team_threads) if (rows * cols >= 32768)
    for (Eigen::Index col = 0; col < cols; ++col) {
        vDSP_vdpsp(src + col * src_stride, 1, dst + static_cast<std::size_t>(col) * dst_stride, 1,
                   static_cast<vDSP_Length>(rows));
    }
}

void cast_mps_float_to_colmajor_double(const float* src, Eigen::Index rows, Eigen::Index cols,
                                       std::size_t src_stride, double* dst, Eigen::Index dst_stride, int num_threads) {
    const int team_threads = host_thread_count(num_threads);
    #pragma omp parallel for schedule(static) num_threads(team_threads) if (rows * cols >= 32768)
    for (Eigen::Index col = 0; col < cols; ++col) {
        vDSP_vspdp(src + static_cast<std::size_t>(col) * src_stride, 1, dst + col * dst_stride, 1,
                   static_cast<vDSP_Length>(rows));
    }
}

void scatter_lower_from_mps_float(id<MTLBuffer> src_buf, NSUInteger row_bytes, MatrixView<float> output, float beta,
                                  int num_threads) {
    const Eigen::Index order = output.rows();
    const auto* src = static_cast<const float*>([src_buf contents]);
    const std::size_t src_stride = static_cast<std::size_t>(row_bytes) / sizeof(float);
    const int team_threads = host_thread_count(num_threads);
    #pragma omp parallel for schedule(dynamic) num_threads(team_threads) if (order >= 256)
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
// symmetric top/bottom diagonal blocks once in Unified Memory and keeps the
// per-iteration vector slabs and MPS kernels alive, so an iterative solve such
// as BatchCG performs no allocations and no kernel construction per iteration.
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
        const MetalDeviceSelection selection = device_pool().select(context, "DeviceFolded(metal)");
        entry_ = selection.entry_;
        if (top_count_ == 0) return;

        const int team_threads = host_thread_count(context.num_threads);
        @autoreleasepool {
            // Materialize symmetric top block (lower triangle of packed_triangles, zero diagonal).
            top_row_bytes_ = mps_row_bytes(top_count_);
            const std::size_t top_bytes = checked_buffer_bytes(static_cast<NSUInteger>(top_count_), top_row_bytes_,
                                                               entry_.device_, "DeviceFolded(metal)");
            top_buf_ = allocate_shared_buffer(entry_.device_, top_bytes, "DeviceFolded(metal)");
            auto* top_ptr = static_cast<float*>([top_buf_ contents]);
            const std::size_t top_stride = static_cast<std::size_t>(top_row_bytes_) / sizeof(float);
            std::memset(top_ptr, 0, top_bytes);
            #pragma omp parallel for schedule(static) num_threads(team_threads) if (top_count_ >= 256)
            for (Eigen::Index col = 0; col < top_count_; ++col) {
                for (Eigen::Index row = col + 1; row < top_count_; ++row) {
                    const float val = packed_triangles(row, col);
                    top_ptr[static_cast<std::size_t>(col) * top_stride + static_cast<std::size_t>(row)] = val;
                    top_ptr[static_cast<std::size_t>(row) * top_stride + static_cast<std::size_t>(col)] = val;
                }
            }
            top_matrix_ = [[MPSMatrix alloc]
                initWithBuffer:top_buf_
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(top_count_)
                                                                     columns:static_cast<NSUInteger>(top_count_)
                                                                    rowBytes:top_row_bytes_
                                                                    dataType:MPSDataTypeFloat32]];
            require_mps_matrix(top_matrix_, "DeviceFolded(metal)");

            if (bottom_count_ > 0) {
                // Materialize symmetric bottom block (upper triangle of packed_triangles, zero diagonal).
                bottom_row_bytes_ = mps_row_bytes(bottom_count_);
                const std::size_t bottom_bytes = checked_buffer_bytes(
                    static_cast<NSUInteger>(bottom_count_), bottom_row_bytes_, entry_.device_, "DeviceFolded(metal)");
                bottom_buf_ = allocate_shared_buffer(entry_.device_, bottom_bytes, "DeviceFolded(metal)");
                auto* bottom_ptr = static_cast<float*>([bottom_buf_ contents]);
                const std::size_t bottom_stride = static_cast<std::size_t>(bottom_row_bytes_) / sizeof(float);
                std::memset(bottom_ptr, 0, bottom_bytes);
                #pragma omp parallel for schedule(static) num_threads(team_threads) if (top_count_ >= 256)
                for (Eigen::Index col = 0; col < bottom_count_; ++col) {
                    for (Eigen::Index row = 0; row < col; ++row) {
                        const float val = packed_triangles(row, col);
                        bottom_ptr[static_cast<std::size_t>(col) * bottom_stride + static_cast<std::size_t>(row)] = val;
                        bottom_ptr[static_cast<std::size_t>(row) * bottom_stride + static_cast<std::size_t>(col)] = val;
                    }
                }
                bottom_matrix_ = [[MPSMatrix alloc]
                    initWithBuffer:bottom_buf_
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(bottom_count_)
                                                                         columns:static_cast<NSUInteger>(bottom_count_)
                                                                        rowBytes:bottom_row_bytes_
                                                                        dataType:MPSDataTypeFloat32]];
                require_mps_matrix(bottom_matrix_, "DeviceFolded(metal)");

                // Store cross_block (bottom_count x top_count col-major) as (top_count x bottom_count row-major).
                cross_row_bytes_ = mps_row_bytes(bottom_count_);
                const std::size_t cross_bytes = checked_buffer_bytes(static_cast<NSUInteger>(top_count_),
                                                                     cross_row_bytes_, entry_.device_, "DeviceFolded(metal)");
                cross_buf_ = allocate_shared_buffer(entry_.device_, cross_bytes, "DeviceFolded(metal)");
                const ConstMatrixView<float> cross_view(cross_block.data(), bottom_count_, top_count_,
                                                        cross_block.outerStride());
                pack_colmajor_float_into(cross_view, cross_buf_, cross_row_bytes_, context.num_threads);
                cross_matrix_ = [[MPSMatrix alloc]
                    initWithBuffer:cross_buf_
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(top_count_)
                                                                         columns:static_cast<NSUInteger>(bottom_count_)
                                                                        rowBytes:cross_row_bytes_
                                                                        dataType:MPSDataTypeFloat32]];
                require_mps_matrix(cross_matrix_, "DeviceFolded(metal)");
            }

            // Upload the diagonal once; both diagonal passes read this buffer at
            // a zero or top_count element offset.
            const std::size_t diag_bytes = static_cast<std::size_t>(diagonal_.size()) * sizeof(float);
            diag_buf_ = allocate_shared_buffer(entry_.device_, diag_bytes, "DeviceFolded(metal)");
            std::memcpy([diag_buf_ contents], diagonal_.data(), diag_bytes);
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
        const MetalDeviceSelection selection = device_pool().select(op_ctx, "DeviceFolded(metal)");

        const Eigen::Index num_cols = mat.cols();
        Matrix product(mat.rows(), num_cols);
        if (mat.rows() == 0 || num_cols == 0 || top_count_ == 0) return product;

        std::lock_guard<std::mutex> lock(apply_mutex_);
        ensure_vector_cache(selection.entry_.device_, num_cols);
        @autoreleasepool {
            const ConstMatrixView<float> top_input(mat.data(), top_count_, num_cols, mat.outerStride());
            pack_colmajor_float_into(top_input, x_top_buf_, top_vec_rb_, op_ctx.num_threads);
            if (bottom_count_ > 0) {
                const ConstMatrixView<float> bottom_input(mat.data() + top_count_, bottom_count_, num_cols,
                                                          mat.outerStride());
                pack_colmajor_float_into(bottom_input, x_bot_buf_, bot_vec_rb_, op_ctx.num_threads);
            }

            id<MTLCommandBuffer> cb = make_command_buffer(selection.queue_, "DeviceFolded(metal)");
            // Y_top = T * X_top  <=>  Y_top_row = X_top_row * T_row
            [top_diag_mm_ encodeToCommandBuffer:cb
                                     leftMatrix:x_top_matrix_
                                    rightMatrix:top_matrix_
                                   resultMatrix:y_top_matrix_];
            if (bottom_count_ > 0) {
                // Y_top += C^T * X_bot  <=>  Y_top_row += X_bot_row * C_row^T
                [top_cross_mm_ encodeToCommandBuffer:cb
                                          leftMatrix:x_bot_matrix_
                                         rightMatrix:cross_matrix_
                                        resultMatrix:y_top_matrix_];
                // Y_bot = B * X_bot  <=>  Y_bot_row = X_bot_row * B_row
                [bot_diag_mm_ encodeToCommandBuffer:cb
                                         leftMatrix:x_bot_matrix_
                                        rightMatrix:bottom_matrix_
                                       resultMatrix:y_bot_matrix_];
                // Y_bot += C * X_top  <=>  Y_bot_row += X_top_row * C_row
                [bot_cross_mm_ encodeToCommandBuffer:cb
                                          leftMatrix:x_top_matrix_
                                         rightMatrix:cross_matrix_
                                        resultMatrix:y_bot_matrix_];
            }
            const NSUInteger top_stride = top_vec_rb_ / sizeof(float);
            encode_add_diagonal_scaled(cb, selection.entry_.add_diag_pso_, y_top_buf_, x_top_buf_, diag_buf_, 0,
                                       static_cast<NSUInteger>(top_count_), static_cast<NSUInteger>(num_cols),
                                       top_stride);
            if (bottom_count_ > 0) {
                const NSUInteger bot_stride = bot_vec_rb_ / sizeof(float);
                encode_add_diagonal_scaled(cb, selection.entry_.add_diag_pso_, y_bot_buf_, x_bot_buf_, diag_buf_,
                                           static_cast<NSUInteger>(top_count_) * sizeof(float),
                                           static_cast<NSUInteger>(bottom_count_),
                                           static_cast<NSUInteger>(num_cols), bot_stride);
            }
            commit_and_wait(cb, "DeviceFolded(metal)");

            unpack_colmajor_float(y_top_buf_, top_vec_rb_,
                                  MatrixView<float>(product.data(), top_count_, num_cols, product.outerStride()),
                                  op_ctx.num_threads);
            if (bottom_count_ > 0) {
                unpack_colmajor_float(
                    y_bot_buf_, bot_vec_rb_,
                    MatrixView<float>(product.data() + top_count_, bottom_count_, num_cols, product.outerStride()),
                    op_ctx.num_threads);
            }
        }
        return product;
    }

  private:
    void ensure_vector_cache(id<MTLDevice> device, Eigen::Index num_cols) const {
        if (cached_num_cols_ == num_cols) return;
        // Invalidate before clearing so an exception during rebuild cannot leave
        // the old width tag behind: a retry with that width must rebuild instead
        // of skipping straight to pack/encode with nil or partial objects. Only
        // positive widths reach this method, so -1 never matches a cache hit.
        cached_num_cols_ = -1;
        x_top_buf_ = nil;
        y_top_buf_ = nil;
        x_bot_buf_ = nil;
        y_bot_buf_ = nil;
        x_top_matrix_ = nil;
        y_top_matrix_ = nil;
        x_bot_matrix_ = nil;
        y_bot_matrix_ = nil;
        top_diag_mm_ = nil;
        top_cross_mm_ = nil;
        bot_diag_mm_ = nil;
        bot_cross_mm_ = nil;

        top_vec_rb_ = mps_row_bytes(top_count_);
        const std::size_t top_vec_bytes = checked_buffer_bytes(static_cast<NSUInteger>(num_cols), top_vec_rb_,
                                                               device, "DeviceFolded(metal)");
        x_top_buf_ = allocate_shared_buffer(device, top_vec_bytes, "DeviceFolded(metal)");
        y_top_buf_ = allocate_shared_buffer(device, top_vec_bytes, "DeviceFolded(metal)");
        x_top_matrix_ = [[MPSMatrix alloc]
            initWithBuffer:x_top_buf_
                descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(num_cols)
                                                                 columns:static_cast<NSUInteger>(top_count_)
                                                                rowBytes:top_vec_rb_
                                                                dataType:MPSDataTypeFloat32]];
        y_top_matrix_ = [[MPSMatrix alloc]
            initWithBuffer:y_top_buf_
                descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(num_cols)
                                                                 columns:static_cast<NSUInteger>(top_count_)
                                                                rowBytes:top_vec_rb_
                                                                dataType:MPSDataTypeFloat32]];
        top_diag_mm_ = [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                         transposeLeft:NO
                                                        transposeRight:NO
                                                            resultRows:static_cast<NSUInteger>(num_cols)
                                                         resultColumns:static_cast<NSUInteger>(top_count_)
                                                       interiorColumns:static_cast<NSUInteger>(top_count_)
                                                                 alpha:1.0
                                                                  beta:0.0];
        require_mps_matrix(x_top_matrix_, "DeviceFolded(metal)");
        require_mps_matrix(y_top_matrix_, "DeviceFolded(metal)");
        require_mps_matrix_multiplication(top_diag_mm_, "DeviceFolded(metal)");
        if (bottom_count_ > 0) {
            bot_vec_rb_ = mps_row_bytes(bottom_count_);
            const std::size_t bot_vec_bytes = checked_buffer_bytes(static_cast<NSUInteger>(num_cols), bot_vec_rb_,
                                                                   device, "DeviceFolded(metal)");
            x_bot_buf_ = allocate_shared_buffer(device, bot_vec_bytes, "DeviceFolded(metal)");
            y_bot_buf_ = allocate_shared_buffer(device, bot_vec_bytes, "DeviceFolded(metal)");
            x_bot_matrix_ = [[MPSMatrix alloc]
                initWithBuffer:x_bot_buf_
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(num_cols)
                                                                     columns:static_cast<NSUInteger>(bottom_count_)
                                                                    rowBytes:bot_vec_rb_
                                                                    dataType:MPSDataTypeFloat32]];
            y_bot_matrix_ = [[MPSMatrix alloc]
                initWithBuffer:y_bot_buf_
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(num_cols)
                                                                     columns:static_cast<NSUInteger>(bottom_count_)
                                                                    rowBytes:bot_vec_rb_
                                                                    dataType:MPSDataTypeFloat32]];
            top_cross_mm_ = [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                              transposeLeft:NO
                                                             transposeRight:YES
                                                                 resultRows:static_cast<NSUInteger>(num_cols)
                                                              resultColumns:static_cast<NSUInteger>(top_count_)
                                                            interiorColumns:static_cast<NSUInteger>(bottom_count_)
                                                                      alpha:1.0
                                                                       beta:1.0];
            bot_diag_mm_ = [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                             transposeLeft:NO
                                                            transposeRight:NO
                                                                resultRows:static_cast<NSUInteger>(num_cols)
                                                             resultColumns:static_cast<NSUInteger>(bottom_count_)
                                                           interiorColumns:static_cast<NSUInteger>(bottom_count_)
                                                                     alpha:1.0
                                                                      beta:0.0];
            bot_cross_mm_ = [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                              transposeLeft:NO
                                                             transposeRight:NO
                                                                 resultRows:static_cast<NSUInteger>(num_cols)
                                                              resultColumns:static_cast<NSUInteger>(bottom_count_)
                                                            interiorColumns:static_cast<NSUInteger>(top_count_)
                                                                      alpha:1.0
                                                                       beta:1.0];
            require_mps_matrix(x_bot_matrix_, "DeviceFolded(metal)");
            require_mps_matrix(y_bot_matrix_, "DeviceFolded(metal)");
            require_mps_matrix_multiplication(top_cross_mm_, "DeviceFolded(metal)");
            require_mps_matrix_multiplication(bot_diag_mm_, "DeviceFolded(metal)");
            require_mps_matrix_multiplication(bot_cross_mm_, "DeviceFolded(metal)");
        }
        cached_num_cols_ = num_cols;
    }

    int device_id_ = 0;
    Eigen::Index top_count_ = 0;
    Eigen::Index bottom_count_ = 0;
    Eigen::VectorXf diagonal_;
    MetalDeviceEntry entry_{};
    id<MTLBuffer> top_buf_ = nil;
    id<MTLBuffer> bottom_buf_ = nil;
    id<MTLBuffer> cross_buf_ = nil;
    id<MTLBuffer> diag_buf_ = nil;
    MPSMatrix* top_matrix_ = nil;
    MPSMatrix* bottom_matrix_ = nil;
    MPSMatrix* cross_matrix_ = nil;
    NSUInteger top_row_bytes_ = 0;
    NSUInteger bottom_row_bytes_ = 0;
    NSUInteger cross_row_bytes_ = 0;

    mutable std::mutex apply_mutex_;
    mutable Eigen::Index cached_num_cols_ = -1;
    mutable id<MTLBuffer> x_top_buf_ = nil;
    mutable id<MTLBuffer> y_top_buf_ = nil;
    mutable id<MTLBuffer> x_bot_buf_ = nil;
    mutable id<MTLBuffer> y_bot_buf_ = nil;
    mutable MPSMatrix* x_top_matrix_ = nil;
    mutable MPSMatrix* y_top_matrix_ = nil;
    mutable MPSMatrix* x_bot_matrix_ = nil;
    mutable MPSMatrix* y_bot_matrix_ = nil;
    mutable MPSMatrixMultiplication* top_diag_mm_ = nil;
    mutable MPSMatrixMultiplication* top_cross_mm_ = nil;
    mutable MPSMatrixMultiplication* bot_diag_mm_ = nil;
    mutable MPSMatrixMultiplication* bot_cross_mm_ = nil;
    mutable NSUInteger top_vec_rb_ = 0;
    mutable NSUInteger bot_vec_rb_ = 0;
};

// Persistent FP32 Metal/MPS partitioned GRM accumulator living in Unified
// Memory across marker blocks. Two input slots pipeline the host conversion of
// the next marker block against the GPU product of the previous one.
class DevicePartitionedGrmMetal final : public PartitionedGrmAccumulator {
  public:
    DevicePartitionedGrmMetal(const ExecutionContext& context, Eigen::Index part_first, Eigen::Index part_rows)
        : num_threads_(context.num_threads),
          part_first_(part_first),
          part_rows_(part_rows),
          total_samples_(part_first + part_rows) {
        const MetalDeviceSelection selection =
            device_pool().select(context, "PartitionedGrmAccumulator(metal)");
        entry_ = selection.entry_;
        queue_ = selection.queue_;
        if (part_rows_ == 0 || total_samples_ == 0) return;

        @autoreleasepool {
            grm_row_bytes_ = mps_row_bytes(part_rows_);
            const std::size_t grm_bytes = checked_buffer_bytes(static_cast<NSUInteger>(total_samples_), grm_row_bytes_,
                                                               entry_.device_, "PartitionedGrmAccumulator(metal)");
            const std::size_t budget_bytes = working_set_budget_bytes(entry_.device_);
            if (grm_bytes > budget_bytes) {
                throw std::runtime_error(
                    "PartitionedGrmAccumulator(metal): partitioned GRM requires " +
                    std::to_string(grm_bytes / (1024 * 1024)) + " MiB of GPU memory (budget: " +
                    std::to_string(budget_bytes / (1024 * 1024)) +
                    " MiB); increase --part total count so each partition fits in GPU memory");
            }
            part_row_bytes_ = mps_row_bytes(part_rows_);
            if (part_first_ > 0) {
                lead_row_bytes_ = mps_row_bytes(part_first_);
            }
            grm_buf_ = allocate_shared_buffer(entry_.device_, grm_bytes, "PartitionedGrmAccumulator(metal)");
            std::memset([grm_buf_ contents], 0, grm_bytes);
            grm_matrix_whole_ = [[MPSMatrix alloc]
                initWithBuffer:grm_buf_
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(total_samples_)
                                                                     columns:static_cast<NSUInteger>(part_rows_)
                                                                    rowBytes:grm_row_bytes_
                                                                    dataType:MPSDataTypeFloat32]];
            grm_matrix_diag_ = [[MPSMatrix alloc]
                initWithBuffer:grm_buf_
                        offset:static_cast<NSUInteger>(part_first_) * grm_row_bytes_
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(part_rows_)
                                                                     columns:static_cast<NSUInteger>(part_rows_)
                                                                    rowBytes:grm_row_bytes_
                                                                    dataType:MPSDataTypeFloat32]];
            require_mps_matrix(grm_matrix_whole_, "PartitionedGrmAccumulator(metal)");
            require_mps_matrix(grm_matrix_diag_, "PartitionedGrmAccumulator(metal)");
            if (part_first_ > 0) {
                grm_matrix_lead_ = [[MPSMatrix alloc]
                    initWithBuffer:grm_buf_
                            offset:0
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(part_first_)
                                                                         columns:static_cast<NSUInteger>(part_rows_)
                                                                        rowBytes:grm_row_bytes_
                                                                        dataType:MPSDataTypeFloat32]];
                require_mps_matrix(grm_matrix_lead_, "PartitionedGrmAccumulator(metal)");
            }
        }
    }

    ~DevicePartitionedGrmMetal() override {
        // Early exit or an exception can leave the GPU reading slot buffers; wait
        // without throwing so their memory is not released under the device.
        for (int slot = 0; slot < 2; ++slot) {
            if (slot_cbs_[slot] != nil) {
                [slot_cbs_[slot] waitUntilCompleted];
                slot_cbs_[slot] = nil;
            }
        }
    }

    void accumulate(ConstMatrixView<double> markers) override {
        std::lock_guard<std::mutex> lock(mutex_);
        if (markers.rows() != total_samples_) {
            throw std::invalid_argument("PartitionedGrmAccumulator(metal): markers rows do not match total_samples");
        }
        if (part_rows_ == 0 || markers.cols() == 0) return;

        const Eigen::Index num_markers = markers.cols();
        const std::size_t part_bytes = checked_buffer_bytes(
            static_cast<NSUInteger>(num_markers), part_row_bytes_, entry_.device_, "PartitionedGrmAccumulator(metal)");
        std::size_t lead_bytes = 0;
        if (part_first_ > 0) {
            lead_bytes = checked_buffer_bytes(static_cast<NSUInteger>(num_markers), lead_row_bytes_, entry_.device_,
                                              "PartitionedGrmAccumulator(metal)");
        }

        // Both pipeline slots retain their high-water staging buffers for the
        // lifetime of this accumulator. Account for the exact post-call footprint
        // before touching slots or pending command buffers so a rejected block
        // leaves the accumulator unchanged and smaller blocks can still run.
        const std::size_t budget_bytes = working_set_budget_bytes(entry_.device_);
        std::size_t remaining_budget = budget_bytes;
        std::size_t required_sat = 0;
        bool fits_budget = true;
        auto add_usage = [&](std::size_t bytes) {
            required_sat = bytes > std::numeric_limits<std::size_t>::max() - required_sat
                               ? std::numeric_limits<std::size_t>::max()
                               : required_sat + bytes;
            if (bytes <= remaining_budget) {
                remaining_budget -= bytes;
            } else {
                remaining_budget = 0;
                fits_budget = false;
            }
        };
        add_usage(static_cast<std::size_t>([grm_buf_ length]));
        for (int i = 0; i < 2; ++i) {
            const std::size_t existing_part =
                part_bufs_[i] != nil ? static_cast<std::size_t>([part_bufs_[i] length]) : 0;
            add_usage(std::max(part_bytes, existing_part));
            if (part_first_ > 0) {
                const std::size_t existing_lead =
                    lead_bufs_[i] != nil ? static_cast<std::size_t>([lead_bufs_[i] length]) : 0;
                add_usage(std::max(lead_bytes, existing_lead));
            }
        }
        if (!fits_budget) {
            const std::size_t mib = 1024 * 1024;
            const std::size_t required_mib = required_sat / mib + (required_sat % mib != 0 ? 1 : 0);
            throw std::runtime_error(
                "PartitionedGrmAccumulator(metal): partitioned GRM and two-slot staging require " +
                std::to_string(required_mib) + " MiB of GPU memory (budget: " +
                std::to_string(budget_bytes / mib) +
                " MiB); increase --part total count or pass smaller marker blocks");
        }

        const int slot = next_slot_;
        next_slot_ ^= 1;
        if (slot_cbs_[slot] != nil) {
            wait_and_check(slot_cbs_[slot], "PartitionedGrmAccumulator(metal)");
            slot_cbs_[slot] = nil;
        }

        @autoreleasepool {
            ensure_kernels(entry_.device_, num_markers);
            if (part_bufs_[slot] == nil || [part_bufs_[slot] length] < part_bytes) {
                part_bufs_[slot] =
                    allocate_shared_buffer(entry_.device_, part_bytes, "PartitionedGrmAccumulator(metal)");
                part_matrices_[slot] = nil;
                lead_matrices_[slot] = nil;
                slot_markers_[slot] = -1;
            }
            if (part_matrices_[slot] == nil || slot_markers_[slot] != num_markers) {
                part_matrices_[slot] = [[MPSMatrix alloc]
                    initWithBuffer:part_bufs_[slot]
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(num_markers)
                                                                         columns:static_cast<NSUInteger>(part_rows_)
                                                                        rowBytes:part_row_bytes_
                                                                        dataType:MPSDataTypeFloat32]];
                lead_matrices_[slot] = nil;
                slot_markers_[slot] = num_markers;
            }
            require_mps_matrix(part_matrices_[slot], "PartitionedGrmAccumulator(metal)");
            if (part_first_ > 0) {
                if (lead_bufs_[slot] == nil || [lead_bufs_[slot] length] < lead_bytes) {
                    lead_bufs_[slot] =
                        allocate_shared_buffer(entry_.device_, lead_bytes, "PartitionedGrmAccumulator(metal)");
                    lead_matrices_[slot] = nil;
                }
                if (lead_matrices_[slot] == nil) {
                    lead_matrices_[slot] = [[MPSMatrix alloc]
                        initWithBuffer:lead_bufs_[slot]
                            descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(num_markers)
                                                                             columns:static_cast<NSUInteger>(part_first_)
                                                                            rowBytes:lead_row_bytes_
                                                                            dataType:MPSDataTypeFloat32]];
                }
                require_mps_matrix(lead_matrices_[slot], "PartitionedGrmAccumulator(metal)");
            }

            const std::size_t part_stride = static_cast<std::size_t>(part_row_bytes_) / sizeof(float);
            cast_colmajor_double_to_mps_float(markers.data() + part_first_, part_rows_, num_markers,
                                              markers.outer_stride(), static_cast<float*>([part_bufs_[slot] contents]),
                                              part_stride, num_threads_);
            if (part_first_ > 0) {
                const std::size_t lead_stride = static_cast<std::size_t>(lead_row_bytes_) / sizeof(float);
                cast_colmajor_double_to_mps_float(markers.data(), part_first_, num_markers, markers.outer_stride(),
                                                  static_cast<float*>([lead_bufs_[slot] contents]), lead_stride,
                                                  num_threads_);
            }

            id<MTLCommandBuffer> cb = make_command_buffer(queue_, "PartitionedGrmAccumulator(metal)");
            if (part_first_ == 0) {
                [mm_whole_ encodeToCommandBuffer:cb
                                      leftMatrix:part_matrices_[slot]
                                     rightMatrix:part_matrices_[slot]
                                    resultMatrix:grm_matrix_whole_];
            } else {
                [mm_lead_ encodeToCommandBuffer:cb
                                     leftMatrix:lead_matrices_[slot]
                                    rightMatrix:part_matrices_[slot]
                                   resultMatrix:grm_matrix_lead_];
                [mm_diag_ encodeToCommandBuffer:cb
                                     leftMatrix:part_matrices_[slot]
                                    rightMatrix:part_matrices_[slot]
                                   resultMatrix:grm_matrix_diag_];
            }
            // Commit without waiting: the other slot keeps the GPU busy while the
            // host converts this block's successor.
            [cb commit];
            slot_cbs_[slot] = cb;
        }
    }

    void finish(MatrixView<double> host_grm) override {
        std::lock_guard<std::mutex> lock(mutex_);
        if (host_grm.rows() != part_rows_ || host_grm.cols() != total_samples_) {
            throw std::invalid_argument("PartitionedGrmAccumulator(metal): host_grm shape mismatch in finish");
        }
        if (part_rows_ == 0 || total_samples_ == 0) return;

        for (int slot = 0; slot < 2; ++slot) {
            if (slot_cbs_[slot] != nil) {
                wait_and_check(slot_cbs_[slot], "PartitionedGrmAccumulator(metal)");
                slot_cbs_[slot] = nil;
            }
        }
        const auto* src = static_cast<const float*>([grm_buf_ contents]);
        const std::size_t src_stride = static_cast<std::size_t>(grm_row_bytes_) / sizeof(float);
        cast_mps_float_to_colmajor_double(src, part_rows_, total_samples_, src_stride, host_grm.data(),
                                          host_grm.outer_stride(), num_threads_);
    }

  private:
    void ensure_kernels(id<MTLDevice> device, Eigen::Index num_markers) {
        if (cached_markers_ == num_markers) return;
        mm_whole_ = nil;
        mm_lead_ = nil;
        mm_diag_ = nil;
        if (part_first_ == 0) {
            mm_whole_ = [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                          transposeLeft:YES
                                                         transposeRight:NO
                                                             resultRows:static_cast<NSUInteger>(part_rows_)
                                                          resultColumns:static_cast<NSUInteger>(part_rows_)
                                                        interiorColumns:static_cast<NSUInteger>(num_markers)
                                                                  alpha:1.0
                                                                   beta:1.0];
            require_mps_matrix_multiplication(mm_whole_, "PartitionedGrmAccumulator(metal)");
        } else {
            mm_lead_ = [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                         transposeLeft:YES
                                                        transposeRight:NO
                                                            resultRows:static_cast<NSUInteger>(part_first_)
                                                         resultColumns:static_cast<NSUInteger>(part_rows_)
                                                       interiorColumns:static_cast<NSUInteger>(num_markers)
                                                                 alpha:1.0
                                                                  beta:1.0];
            mm_diag_ = [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                         transposeLeft:YES
                                                        transposeRight:NO
                                                            resultRows:static_cast<NSUInteger>(part_rows_)
                                                         resultColumns:static_cast<NSUInteger>(part_rows_)
                                                       interiorColumns:static_cast<NSUInteger>(num_markers)
                                                                 alpha:1.0
                                                                  beta:1.0];
            require_mps_matrix_multiplication(mm_lead_, "PartitionedGrmAccumulator(metal)");
            require_mps_matrix_multiplication(mm_diag_, "PartitionedGrmAccumulator(metal)");
        }
        cached_markers_ = num_markers;
    }

    int num_threads_ = 0;
    Eigen::Index part_first_ = 0;
    Eigen::Index part_rows_ = 0;
    Eigen::Index total_samples_ = 0;
    MetalDeviceEntry entry_{};
    // Fixed queue for every command buffer of this accumulator: Metal orders
    // command buffers within one queue and queues are thread-safe, so grm_buf_
    // read-modify-write updates stay ordered across thread migration, unlike
    // separate per-thread queues with no cross-queue hazard tracking.
    id<MTLCommandQueue> queue_ = nil;
    id<MTLBuffer> grm_buf_ = nil;
    MPSMatrix* grm_matrix_whole_ = nil;
    MPSMatrix* grm_matrix_lead_ = nil;
    MPSMatrix* grm_matrix_diag_ = nil;
    NSUInteger grm_row_bytes_ = 0;
    NSUInteger part_row_bytes_ = 0;
    NSUInteger lead_row_bytes_ = 0;
    // Per-instance lock for two-slot/kernel/cache state and command-buffer
    // access; other accumulators stay independent and commits remain async.
    std::mutex mutex_;
    id<MTLBuffer> part_bufs_[2] = {nil, nil};
    id<MTLBuffer> lead_bufs_[2] = {nil, nil};
    MPSMatrix* part_matrices_[2] = {nil, nil};
    MPSMatrix* lead_matrices_[2] = {nil, nil};
    Eigen::Index slot_markers_[2] = {-1, -1};
    id<MTLCommandBuffer> slot_cbs_[2] = {nil, nil};
    int next_slot_ = 0;
    Eigen::Index cached_markers_ = -1;
    MPSMatrixMultiplication* mm_whole_ = nil;
    MPSMatrixMultiplication* mm_lead_ = nil;
    MPSMatrixMultiplication* mm_diag_ = nil;
};

int narrow_ld_index(Eigen::Index value, const char* name) {
    if (value > static_cast<Eigen::Index>(std::numeric_limits<int>::max())) {
        throw std::overflow_error(std::string("compute_ld_window(metal): ") + name + " exceeds the 32-bit Metal index range");
    }
    return static_cast<int>(value);
}

struct PendingLdStrip {
    // Exception unwinding must finish submitted work before thread-local
    // scratch can be reused. Do not replace the original exception with a
    // status error during this cleanup.
    ~PendingLdStrip() noexcept {
        if (command_buffer_ != nil) [command_buffer_ waitUntilCompleted];
    }

    int row_start_ = 0;
    int block_rows_ = 0;
    int stride_ = 0;
    int need_ = 0;
    id<MTLCommandBuffer> command_buffer_ = nil;
    bool active_ = false;
};

void deliver_ld_strip(PendingLdStrip& pending, id<MTLBuffer> within_buf, NSUInteger within_row_bytes,
                      id<MTLBuffer> cross_buf, NSUInteger cross_row_bytes, std::vector<float>& within_f,
                      std::vector<float>& cross_f, int num_threads, const LdStripConsumer& on_strip) {
    wait_and_check(pending.command_buffer_, "compute_ld_window(metal)");
    const int team_threads = host_thread_count(num_threads);
    const float* within_ptr = nullptr;
    if (within_row_bytes == static_cast<NSUInteger>(pending.stride_) * sizeof(float)) {
        // Already contiguous row-major strip rows: hand the shared buffer to the
        // consumer without copying.
        within_ptr = static_cast<const float*>([within_buf contents]);
    } else {
        within_f.resize(static_cast<std::size_t>(pending.block_rows_) * static_cast<std::size_t>(pending.stride_));
        const auto* within_src = static_cast<const float*>([within_buf contents]);
        const std::size_t within_src_stride = static_cast<std::size_t>(within_row_bytes) / sizeof(float);
        const std::size_t copy_bytes = static_cast<std::size_t>(pending.stride_) * sizeof(float);
        const std::size_t total_elems =
            static_cast<std::size_t>(pending.block_rows_) * static_cast<std::size_t>(pending.stride_);
        #pragma omp parallel for schedule(static) num_threads(team_threads) if (total_elems >= 65536)
        for (int col = 0; col < pending.block_rows_; ++col) {
            std::memcpy(within_f.data() + static_cast<std::size_t>(col) * static_cast<std::size_t>(pending.stride_),
                        within_src + static_cast<std::size_t>(col) * within_src_stride, copy_bytes);
        }
        within_ptr = within_f.data();
    }

    const float* cross_ptr = nullptr;
    if (pending.need_ > 0) {
        if (cross_row_bytes == static_cast<NSUInteger>(pending.need_) * sizeof(float)) {
            cross_ptr = static_cast<const float*>([cross_buf contents]);
        } else {
            cross_f.resize(static_cast<std::size_t>(pending.block_rows_) * static_cast<std::size_t>(pending.need_));
            const auto* cross_src = static_cast<const float*>([cross_buf contents]);
            const std::size_t cross_src_stride = static_cast<std::size_t>(cross_row_bytes) / sizeof(float);
            const std::size_t copy_bytes = static_cast<std::size_t>(pending.need_) * sizeof(float);
            const std::size_t total_elems =
                static_cast<std::size_t>(pending.block_rows_) * static_cast<std::size_t>(pending.need_);
            #pragma omp parallel for schedule(static) num_threads(team_threads) if (total_elems >= 65536)
            for (int col = 0; col < pending.block_rows_; ++col) {
                std::memcpy(cross_f.data() + static_cast<std::size_t>(col) * static_cast<std::size_t>(pending.need_),
                            cross_src + static_cast<std::size_t>(col) * cross_src_stride, copy_bytes);
            }
            cross_ptr = cross_f.data();
        }
    }
    on_strip(pending.row_start_, pending.block_rows_, pending.stride_, pending.need_, within_ptr, cross_ptr);
    pending.active_ = false;
    pending.command_buffer_ = nil;
}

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
        const MetalDeviceSelection selection = device_pool().select(context, "gemm(metal)");
        id<MTLDevice> device = selection.entry_.device_;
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
            const NSUInteger lhs_rb = mps_row_bytes(lhs.rows());
            const NSUInteger rhs_rb = mps_row_bytes(rhs.rows());
            const NSUInteger out_rb = mps_row_bytes(product_rows);
            // Full matrix byte counts feed only the working-set fit test; the
            // out-of-core path allocates tiles instead of full matrices.
            const std::size_t lhs_bytes = checked_byte_size(static_cast<NSUInteger>(lhs.cols()), lhs_rb, "gemm(metal)");
            const std::size_t rhs_bytes = checked_byte_size(static_cast<NSUInteger>(rhs.cols()), rhs_rb, "gemm(metal)");
            const std::size_t out_bytes =
                checked_byte_size(static_cast<NSUInteger>(product_cols), out_rb, "gemm(metal)");
            const std::size_t budget_bytes = working_set_budget_bytes(device);
            const bool fits_in_core = lhs_bytes <= budget_bytes && rhs_bytes <= budget_bytes - lhs_bytes &&
                                      out_bytes <= budget_bytes - lhs_bytes - rhs_bytes;
            if (fits_in_core) {
                check_max_buffer_length(lhs_bytes, device, "gemm(metal)");
                check_max_buffer_length(rhs_bytes, device, "gemm(metal)");
                check_max_buffer_length(out_bytes, device, "gemm(metal)");
                id<MTLBuffer> lhs_buf = acquire_scratch(context.device_id, device, 0, lhs_bytes, "gemm(metal)");
                id<MTLBuffer> rhs_buf = acquire_scratch(context.device_id, device, 1, rhs_bytes, "gemm(metal)");
                id<MTLBuffer> out_buf = acquire_scratch(context.device_id, device, 2, out_bytes, "gemm(metal)");
                pack_colmajor_float_into(lhs, lhs_buf, lhs_rb, context.num_threads);
                pack_colmajor_float_into(rhs, rhs_buf, rhs_rb, context.num_threads);
                if (beta != 0.0f) {
                    pack_colmajor_float_into(ConstMatrixView<float>(output), out_buf, out_rb, context.num_threads);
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
                    [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                      transposeLeft:rhs_transposed ? YES : NO
                                                     transposeRight:lhs_transposed ? YES : NO
                                                         resultRows:static_cast<NSUInteger>(product_cols)
                                                      resultColumns:static_cast<NSUInteger>(product_rows)
                                                    interiorColumns:static_cast<NSUInteger>(inner_lhs)
                                                              alpha:static_cast<double>(alpha)
                                                               beta:static_cast<double>(beta)];
                require_mps_matrix(mat_lhs, "gemm(metal)");
                require_mps_matrix(mat_rhs, "gemm(metal)");
                require_mps_matrix(mat_out, "gemm(metal)");
                require_mps_matrix_multiplication(mm, "gemm(metal)");
                id<MTLCommandBuffer> cb = make_command_buffer(selection.queue_, "gemm(metal)");
                [mm encodeToCommandBuffer:cb leftMatrix:mat_rhs rightMatrix:mat_lhs resultMatrix:mat_out];
                commit_and_wait(cb, "gemm(metal)");
                unpack_colmajor_float(out_buf, out_rb, output, context.num_threads);
                return;
            }

            // Out-of-core tiled path: stream one output tile plus its lhs/rhs
            // slabs through three reusable buffers. Candidate tiles are not yet
            // allocated: shrink overflow-checked sizes until they fit both the
            // budget and maxBufferLength; actual tile allocations re-check
            // maxBufferLength below via checked_buffer_bytes.
            const std::size_t max_buffer_bytes = static_cast<std::size_t>([device maxBufferLength]);
            Eigen::Index tile_rows = product_rows;
            Eigen::Index tile_cols = product_cols;
            while (tile_rows > 0 && tile_cols > 0) {
                const NSUInteger lhs_block_rb = mps_row_bytes(lhs_transposed ? inner_lhs : tile_rows);
                const NSUInteger lhs_block_cols = static_cast<NSUInteger>(lhs_transposed ? tile_rows : inner_lhs);
                const std::size_t tile_lhs_bytes = checked_byte_size(lhs_block_cols, lhs_block_rb, "gemm(metal)");
                const NSUInteger rhs_block_rb = mps_row_bytes(rhs_transposed ? tile_cols : inner_lhs);
                const NSUInteger rhs_block_cols = static_cast<NSUInteger>(rhs_transposed ? inner_lhs : tile_cols);
                const std::size_t tile_rhs_bytes = checked_byte_size(rhs_block_cols, rhs_block_rb, "gemm(metal)");
                const NSUInteger tile_out_rb = mps_row_bytes(tile_rows);
                const std::size_t tile_out_bytes =
                    checked_byte_size(static_cast<NSUInteger>(tile_cols), tile_out_rb, "gemm(metal)");
                if (tile_lhs_bytes <= budget_bytes && tile_rhs_bytes <= budget_bytes - tile_lhs_bytes &&
                    tile_out_bytes <= budget_bytes - tile_lhs_bytes - tile_rhs_bytes &&
                    tile_lhs_bytes <= max_buffer_bytes && tile_rhs_bytes <= max_buffer_bytes &&
                    tile_out_bytes <= max_buffer_bytes) {
                    break;
                }
                if (tile_rows >= tile_cols && tile_rows > 1) {
                    tile_rows = (tile_rows + 1) / 2;
                } else if (tile_cols > 1) {
                    tile_cols = (tile_cols + 1) / 2;
                } else {
                    tile_rows = 0;
                    break;
                }
            }
            if (tile_rows <= 0 || tile_cols <= 0) {
                throw std::runtime_error("gemm(metal): insufficient GPU memory for even a single output tile");
            }

            const NSUInteger lhs_tile_rb = mps_row_bytes(lhs_transposed ? inner_lhs : tile_rows);
            const std::size_t lhs_tile_bytes = checked_buffer_bytes(
                static_cast<NSUInteger>(lhs_transposed ? tile_rows : inner_lhs), lhs_tile_rb, device, "gemm(metal)");
            const NSUInteger rhs_tile_rb = mps_row_bytes(rhs_transposed ? tile_cols : inner_lhs);
            const std::size_t rhs_tile_bytes = checked_buffer_bytes(
                static_cast<NSUInteger>(rhs_transposed ? inner_lhs : tile_cols), rhs_tile_rb, device, "gemm(metal)");
            const NSUInteger out_tile_rb = mps_row_bytes(tile_rows);
            const std::size_t out_tile_bytes =
                checked_buffer_bytes(static_cast<NSUInteger>(tile_cols), out_tile_rb, device, "gemm(metal)");
            id<MTLBuffer> lhs_tile_buf =
                acquire_scratch(context.device_id, device, 3, lhs_tile_bytes, "gemm(metal)");
            id<MTLBuffer> rhs_tile_buf =
                acquire_scratch(context.device_id, device, 4, rhs_tile_bytes, "gemm(metal)");
            id<MTLBuffer> out_tile_buf =
                acquire_scratch(context.device_id, device, 5, out_tile_bytes, "gemm(metal)");

            for (Eigen::Index row0 = 0; row0 < product_rows; row0 += tile_rows) {
                const Eigen::Index cur_rows = std::min(tile_rows, product_rows - row0);
                const Eigen::Index lhs_block_rows = lhs_transposed ? inner_lhs : cur_rows;
                const Eigen::Index lhs_block_cols = lhs_transposed ? cur_rows : inner_lhs;
                const Eigen::Index lhs_row_offset = lhs_transposed ? 0 : row0;
                const Eigen::Index lhs_col_offset = lhs_transposed ? row0 : 0;
                const NSUInteger lhs_block_rb = mps_row_bytes(lhs_block_rows);
                pack_submatrix_float_into(lhs, lhs_row_offset, lhs_col_offset, lhs_block_rows, lhs_block_cols,
                                          lhs_tile_buf, lhs_block_rb, context.num_threads);
                for (Eigen::Index col0 = 0; col0 < product_cols; col0 += tile_cols) {
                    const Eigen::Index cur_cols = std::min(tile_cols, product_cols - col0);
                    const Eigen::Index rhs_block_rows = rhs_transposed ? cur_cols : inner_lhs;
                    const Eigen::Index rhs_block_cols = rhs_transposed ? inner_lhs : cur_cols;
                    const Eigen::Index rhs_row_offset = rhs_transposed ? col0 : 0;
                    const Eigen::Index rhs_col_offset = rhs_transposed ? 0 : col0;
                    const NSUInteger rhs_block_rb = mps_row_bytes(rhs_block_rows);
                    pack_submatrix_float_into(rhs, rhs_row_offset, rhs_col_offset, rhs_block_rows, rhs_block_cols,
                                              rhs_tile_buf, rhs_block_rb, context.num_threads);
                    const NSUInteger tile_out_rb_now = mps_row_bytes(cur_rows);
                    if (beta != 0.0f) {
                        pack_submatrix_float_into(ConstMatrixView<float>(output), row0, col0, cur_rows, cur_cols,
                                                  out_tile_buf, tile_out_rb_now, context.num_threads);
                    }

                    MPSMatrix* mat_lhs = [[MPSMatrix alloc]
                        initWithBuffer:lhs_tile_buf
                            descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(lhs_block_cols)
                                                                             columns:static_cast<NSUInteger>(lhs_block_rows)
                                                                            rowBytes:lhs_block_rb
                                                                            dataType:MPSDataTypeFloat32]];
                    MPSMatrix* mat_rhs = [[MPSMatrix alloc]
                        initWithBuffer:rhs_tile_buf
                            descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(rhs_block_cols)
                                                                             columns:static_cast<NSUInteger>(rhs_block_rows)
                                                                            rowBytes:rhs_block_rb
                                                                            dataType:MPSDataTypeFloat32]];
                    MPSMatrix* mat_out = [[MPSMatrix alloc]
                        initWithBuffer:out_tile_buf
                            descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(cur_cols)
                                                                             columns:static_cast<NSUInteger>(cur_rows)
                                                                            rowBytes:tile_out_rb_now
                                                                            dataType:MPSDataTypeFloat32]];
                    MPSMatrixMultiplication* mm =
                        [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                          transposeLeft:rhs_transposed ? YES : NO
                                                         transposeRight:lhs_transposed ? YES : NO
                                                             resultRows:static_cast<NSUInteger>(cur_cols)
                                                          resultColumns:static_cast<NSUInteger>(cur_rows)
                                                        interiorColumns:static_cast<NSUInteger>(inner_lhs)
                                                                  alpha:static_cast<double>(alpha)
                                                                   beta:static_cast<double>(beta)];
                    require_mps_matrix(mat_lhs, "gemm(metal)");
                    require_mps_matrix(mat_rhs, "gemm(metal)");
                    require_mps_matrix(mat_out, "gemm(metal)");
                    require_mps_matrix_multiplication(mm, "gemm(metal)");
                    id<MTLCommandBuffer> cb = make_command_buffer(selection.queue_, "gemm(metal)");
                    [mm encodeToCommandBuffer:cb leftMatrix:mat_rhs rightMatrix:mat_lhs resultMatrix:mat_out];
                    commit_and_wait(cb, "gemm(metal)");
                    unpack_submatrix_float(out_tile_buf, tile_out_rb_now, output, row0, col0, cur_rows, cur_cols,
                                           context.num_threads);
                }
            }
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
        const MetalDeviceSelection selection = device_pool().select(context, "syrk_lower(metal)");
        id<MTLDevice> device = selection.entry_.device_;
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
            const NSUInteger in_rb = mps_row_bytes(order);
            const NSUInteger out_rb = mps_row_bytes(order);
            const std::size_t in_bytes =
                checked_buffer_bytes(static_cast<NSUInteger>(inner), in_rb, device, "syrk_lower(metal)");
            const std::size_t out_bytes =
                checked_buffer_bytes(static_cast<NSUInteger>(order), out_rb, device, "syrk_lower(metal)");
            const std::size_t budget_bytes = working_set_budget_bytes(device);
            if (in_bytes > budget_bytes || out_bytes > budget_bytes - in_bytes) {
                const std::size_t mib = 1024 * 1024;
                const std::size_t required_mib =
                    in_bytes / mib + out_bytes / mib + ((in_bytes % mib) + (out_bytes % mib) + mib - 1) / mib;
                throw std::runtime_error(
                    "syrk_lower(metal): input and output require " + std::to_string(required_mib) +
                    " MiB of GPU memory (budget: " + std::to_string(budget_bytes / mib) + " MiB)");
            }
            id<MTLBuffer> in_buf = acquire_scratch(context.device_id, device, 6, in_bytes, "syrk_lower(metal)");
            id<MTLBuffer> out_buf = acquire_scratch(context.device_id, device, 7, out_bytes, "syrk_lower(metal)");
            pack_colmajor_float_into(input, in_buf, in_rb, context.num_threads);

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

            require_mps_matrix(mat_in, "syrk_lower(metal)");
            require_mps_matrix(mat_out, "syrk_lower(metal)");

            // Column-major A * A^T equals row-major A_row^T * A_row.
            id<MTLCommandBuffer> cb = make_command_buffer(selection.queue_, "syrk_lower(metal)");
            if (order < 512) {
                MPSMatrixMultiplication* mm =
                    [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                      transposeLeft:YES
                                                     transposeRight:NO
                                                         resultRows:static_cast<NSUInteger>(order)
                                                      resultColumns:static_cast<NSUInteger>(order)
                                                    interiorColumns:static_cast<NSUInteger>(inner)
                                                              alpha:static_cast<double>(alpha)
                                                               beta:0.0];
                require_mps_matrix_multiplication(mm, "syrk_lower(metal)");
                [mm encodeToCommandBuffer:cb leftMatrix:mat_in rightMatrix:mat_in resultMatrix:mat_out];
            } else {
                // Only block tiles at or below the diagonal are needed. The
                // transposed row-major result places output rows [col0, col0+bc)
                // and columns [row0, row0+br), so origins are (0, col0) for the
                // untransposed left operand, (0, row0) for the right one and
                // (col0, row0) for the result (MTLOrigin x is the row).
                const Eigen::Index tile = std::max<Eigen::Index>(256, (order + 7) / 8);
                for (Eigen::Index row0 = 0; row0 < order; row0 += tile) {
                    const Eigen::Index tile_rows = std::min(tile, order - row0);
                    for (Eigen::Index col0 = 0; col0 <= row0; col0 += tile) {
                        const Eigen::Index tile_cols = std::min(tile, order - col0);
                        MPSMatrixMultiplication* mm =
                            [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                              transposeLeft:YES
                                                             transposeRight:NO
                                                                 resultRows:static_cast<NSUInteger>(tile_cols)
                                                              resultColumns:static_cast<NSUInteger>(tile_rows)
                                                            interiorColumns:static_cast<NSUInteger>(inner)
                                                                      alpha:static_cast<double>(alpha)
                                                                       beta:0.0];
                        require_mps_matrix_multiplication(mm, "syrk_lower(metal)");
                        mm.leftMatrixOrigin = MTLOriginMake(0, static_cast<NSUInteger>(col0), 0);
                        mm.rightMatrixOrigin = MTLOriginMake(0, static_cast<NSUInteger>(row0), 0);
                        mm.resultMatrixOrigin = MTLOriginMake(static_cast<NSUInteger>(col0),
                                                              static_cast<NSUInteger>(row0), 0);
                        [mm encodeToCommandBuffer:cb leftMatrix:mat_in rightMatrix:mat_in resultMatrix:mat_out];
                    }
                }
            }
            commit_and_wait(cb, "syrk_lower(metal)");
            // Scatter only the lower triangle so the strict upper triangle is untouched.
            scatter_lower_from_mps_float(out_buf, out_rb, output, beta, context.num_threads);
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

std::string device_name(const ExecutionContext& context) {
    const MetalDeviceSelection selection = device_pool().select(context, "device_name(metal)");
    @autoreleasepool {
        NSString* label = [selection.entry_.device_ name];
        const char* utf8 = label != nil ? [label UTF8String] : nullptr;
        return utf8 != nullptr && utf8[0] != '\0' ? std::string(utf8) : std::string("unknown");
    }
}

void compute_ld_window(const ExecutionContext& context, ConstMatrixView<double> current, ConstMatrixView<double> next,
                       double alpha, const std::vector<uint32_t>& band_sizes, const LdStripConsumer& on_strip) {
    const MetalDeviceSelection selection = device_pool().select(context, "compute_ld_window(metal)");
    id<MTLDevice> device = selection.entry_.device_;
    const int num_rows = narrow_ld_index(current.rows(), "current.rows");
    const int num_cur = narrow_ld_index(current.cols(), "current.cols");
    const int num_next = narrow_ld_index(next.cols(), "next.cols");
    if (num_rows == 0 || num_cur == 0) return;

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
        const std::size_t cur_bytes = checked_buffer_bytes(static_cast<NSUInteger>(num_cur), win_rb, device,
                                                           "compute_ld_window(metal)");
        id<MTLBuffer> cur_buf = acquire_scratch(context.device_id, device, 10, cur_bytes, "compute_ld_window(metal)");
        cast_colmajor_double_to_mps_float(current.data(), current.rows(), current.cols(), current.outer_stride(),
                                          static_cast<float*>([cur_buf contents]), win_stride, context.num_threads);

        id<MTLBuffer> next_buf = nil;
        if (max_next_need > 0) {
            const std::size_t next_bytes = checked_buffer_bytes(static_cast<NSUInteger>(max_next_need), win_rb, device,
                                                                "compute_ld_window(metal)");
            next_buf = acquire_scratch(context.device_id, device, 11, next_bytes, "compute_ld_window(metal)");
            cast_colmajor_double_to_mps_float(next.data(), next.rows(), max_next_need, next.outer_stride(),
                                              static_cast<float*>([next_buf contents]), win_stride,
                                              context.num_threads);
        }

        // Size each strip so two in-flight slots fit the working-set budget.
        const NSUInteger within_row_bytes = mps_row_bytes(num_cur);
        const NSUInteger cross_row_bytes_max = max_next_need > 0 ? mps_row_bytes(max_next_need) : 0;
        const std::size_t bytes_per_strip_row =
            static_cast<std::size_t>(within_row_bytes) + static_cast<std::size_t>(cross_row_bytes_max);
        const std::size_t slot_budget = working_set_budget_bytes(device) / 2;
        const std::size_t strip_limit = bytes_per_strip_row > 0
                                            ? std::max<std::size_t>(1, slot_budget / bytes_per_strip_row)
                                            : static_cast<std::size_t>(num_cur);
        const int strip_width =
            static_cast<int>(std::min<std::size_t>(strip_limit, static_cast<std::size_t>(std::min(num_cur, 2048))));
        const std::size_t within_bytes = checked_buffer_bytes(static_cast<NSUInteger>(strip_width), within_row_bytes,
                                                              device, "compute_ld_window(metal)");
        id<MTLBuffer> within_bufs[2] = {nil, nil};
        id<MTLBuffer> cross_bufs[2] = {nil, nil};
        for (int slot = 0; slot < 2; ++slot) {
            within_bufs[slot] = acquire_scratch(context.device_id, device, 12 + slot, within_bytes,
                                                "compute_ld_window(metal)");
            if (max_next_need > 0) {
                const std::size_t cross_bytes = checked_buffer_bytes(
                    static_cast<NSUInteger>(strip_width), cross_row_bytes_max, device, "compute_ld_window(metal)");
                cross_bufs[slot] = acquire_scratch(context.device_id, device, 14 + slot, cross_bytes,
                                                   "compute_ld_window(metal)");
            }
        }

        PendingLdStrip pending[2];
        std::vector<float> within_f;
        std::vector<float> cross_f;
        int next_slot = 0;

        for (int row_start = 0; row_start < num_cur; row_start += strip_width) {
            const int block_rows = std::min(strip_width, num_cur - row_start);
            const int stride = num_cur - row_start;
            const int slot = next_slot;
            next_slot ^= 1;
            if (pending[slot].active_) {
                deliver_ld_strip(pending[slot], within_bufs[slot], within_row_bytes, cross_bufs[slot],
                                 cross_row_bytes_max, within_f, cross_f, context.num_threads, on_strip);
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
                initWithBuffer:within_bufs[slot]
                    descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(block_rows)
                                                                     columns:static_cast<NSUInteger>(stride)
                                                                    rowBytes:within_row_bytes
                                                                    dataType:MPSDataTypeFloat32]];

            id<MTLCommandBuffer> cb = make_command_buffer(selection.queue_, "compute_ld_window(metal)");
            MPSMatrixMultiplication* within_mm =
                [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                  transposeLeft:NO
                                                 transposeRight:YES
                                                     resultRows:static_cast<NSUInteger>(block_rows)
                                                  resultColumns:static_cast<NSUInteger>(stride)
                                                interiorColumns:static_cast<NSUInteger>(num_rows)
                                                          alpha:alpha
                                                           beta:0.0];
            require_mps_matrix(mat_strip, "compute_ld_window(metal)");
            require_mps_matrix(mat_tail, "compute_ld_window(metal)");
            require_mps_matrix(mat_within, "compute_ld_window(metal)");
            require_mps_matrix_multiplication(within_mm, "compute_ld_window(metal)");
            [within_mm encodeToCommandBuffer:cb leftMatrix:mat_strip rightMatrix:mat_tail resultMatrix:mat_within];

            if (need > 0) {
                MPSMatrix* mat_next = [[MPSMatrix alloc]
                    initWithBuffer:next_buf
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(need)
                                                                         columns:static_cast<NSUInteger>(num_rows)
                                                                        rowBytes:win_rb
                                                                        dataType:MPSDataTypeFloat32]];
                MPSMatrix* mat_cross = [[MPSMatrix alloc]
                    initWithBuffer:cross_bufs[slot]
                        descriptor:[MPSMatrixDescriptor matrixDescriptorWithRows:static_cast<NSUInteger>(block_rows)
                                                                         columns:static_cast<NSUInteger>(need)
                                                                        rowBytes:cross_row_bytes_max
                                                                        dataType:MPSDataTypeFloat32]];
                MPSMatrixMultiplication* cross_mm =
                    [[MPSMatrixMultiplication alloc] initWithDevice:device
                                                      transposeLeft:NO
                                                     transposeRight:YES
                                                         resultRows:static_cast<NSUInteger>(block_rows)
                                                      resultColumns:static_cast<NSUInteger>(need)
                                                    interiorColumns:static_cast<NSUInteger>(num_rows)
                                                              alpha:alpha
                                                               beta:0.0];
                require_mps_matrix(mat_next, "compute_ld_window(metal)");
                require_mps_matrix(mat_cross, "compute_ld_window(metal)");
                require_mps_matrix_multiplication(cross_mm, "compute_ld_window(metal)");
                [cross_mm encodeToCommandBuffer:cb leftMatrix:mat_strip rightMatrix:mat_next resultMatrix:mat_cross];
            }

            // Submit without waiting; the other slot's strip keeps the GPU busy
            // while this strip is encoded and the host prepares the next one.
            [cb commit];
            pending[slot].row_start_ = row_start;
            pending[slot].block_rows_ = block_rows;
            pending[slot].stride_ = stride;
            pending[slot].need_ = need;
            pending[slot].command_buffer_ = cb;
            pending[slot].active_ = true;
        }

        // Drain in submission order: after an even number of strips slot 1 was
        // submitted last, after an odd number slot 0 was.
        const bool even_strip_count = ((num_cur + strip_width - 1) / strip_width) % 2 == 0;
        for (int step = 0; step < 2; ++step) {
            const int slot = even_strip_count ? step : 1 - step;
            if (pending[slot].active_) {
                deliver_ld_strip(pending[slot], within_bufs[slot], within_row_bytes, cross_bufs[slot],
                                 cross_row_bytes_max, within_f, cross_f, context.num_threads, on_strip);
            }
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
