// Real Metal regression for cross-thread use of one DevicePartitionedGrmMetal:
// sequential migration across short-lived std::threads (including constructing
// on a thread that exits first) and concurrent multi-thread accumulate followed
// by finish, all compared against an independent double-precision CPU oracle.
// Objective-C swizzling records only opted-in test threads' command buffers
// (no production hooks) to verify one fixed MTLCommandQueue across threads.
// Returns 77 (CTest skip) when built on a host without an available Metal GPU.
#include "linalg/ExecutionContext.hpp"
#include "linalg/MatrixView.hpp"
#include "linalg/PartitionedGrmAccumulator.h"
#include "backend/metal/metal_test_init.h"

#include <Eigen/Dense>
#include <Foundation/Foundation.h>
#include <Metal/Metal.h>
#include <objc/runtime.h>

#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

constexpr double SENTINEL_VALUE = -12345.0;

struct CaptureState {
    std::vector<__strong id<MTLCommandQueue>> queues_;
    std::vector<__strong id<MTLCommandBuffer>> command_buffers_;
};

// thread_local opt-in keeps other threads unrecorded and gives each worker its
// own buffer, so the hook never takes a lock or writes shared state.
thread_local CaptureState* active_capture = nullptr;

typedef id<MTLCommandBuffer> (*CommandBufferFn)(id, SEL);

CommandBufferFn original_command_buffer_fn = nullptr;

id<MTLCommandBuffer> recording_command_buffer(id self_obj, SEL cmd) {
    id<MTLCommandBuffer> command_buffer = original_command_buffer_fn(self_obj, cmd);
    if (active_capture != nullptr) {
        active_capture->queues_.push_back(self_obj);
        active_capture->command_buffers_.push_back(command_buffer);
    }
    return command_buffer;
}

class CommandBufferSwizzleGuard {
  public:
    explicit CommandBufferSwizzleGuard(id<MTLCommandQueue> sample_queue) {
        Class queue_class = [sample_queue class];
        const SEL selector = @selector(commandBuffer);
        Method inherited_method = class_getInstanceMethod(queue_class, selector);
        original_imp_ = method_getImplementation(inherited_method);
        original_command_buffer_fn = reinterpret_cast<CommandBufferFn>(original_imp_);
        if (!class_addMethod(queue_class, selector, reinterpret_cast<IMP>(&recording_command_buffer),
                             method_getTypeEncoding(inherited_method))) {
            method_setImplementation(class_getInstanceMethod(queue_class, selector),
                                     reinterpret_cast<IMP>(&recording_command_buffer));
        }
        own_method_ = class_getInstanceMethod(queue_class, selector);
    }

    ~CommandBufferSwizzleGuard() {
        method_setImplementation(own_method_, original_imp_);
        original_command_buffer_fn = nullptr;
    }

    CommandBufferSwizzleGuard(const CommandBufferSwizzleGuard&) = delete;
    CommandBufferSwizzleGuard& operator=(const CommandBufferSwizzleGuard&) = delete;

  private:
    Method own_method_ = nullptr;
    IMP original_imp_ = nullptr;
};

class CaptureScope {
  public:
    explicit CaptureScope(CaptureState& state) : previous_(active_capture) {
        active_capture = &state;
    }

    ~CaptureScope() {
        active_capture = previous_;
    }

    CaptureScope(const CaptureScope&) = delete;
    CaptureScope& operator=(const CaptureScope&) = delete;

  private:
    CaptureState* previous_ = nullptr;
};

double marker_value(std::size_t block_index, Eigen::Index row, Eigen::Index col) {
    std::uint32_t bits = static_cast<std::uint32_t>(block_index * 0x9e3779b9u) ^
                         static_cast<std::uint32_t>(static_cast<std::uint64_t>(row) * 0x85ebca6bu) ^
                         static_cast<std::uint32_t>(static_cast<std::uint64_t>(col) * 0xc2b2ae35u);
    bits ^= bits >> 16;
    bits *= 0x7feb352du;
    bits ^= bits >> 15;
    bits *= 0x846ca68bu;
    bits ^= bits >> 16;
    return static_cast<double>(bits & 0xffffffu) / 8388608.0 - 1.0;
}

std::vector<Eigen::MatrixXd> make_blocks(const std::vector<Eigen::Index>& widths, Eigen::Index total_samples,
                                         std::size_t seed_offset) {
    std::vector<Eigen::MatrixXd> blocks;
    blocks.reserve(widths.size());
    for (std::size_t idx = 0; idx < widths.size(); ++idx) {
        const Eigen::Index cols = widths[idx];
        Eigen::MatrixXd block(total_samples, cols);
        for (Eigen::Index col = 0; col < cols; ++col) {
            for (Eigen::Index row = 0; row < total_samples; ++row) {
                block(row, col) = marker_value(seed_offset + idx, row, col);
            }
        }
        blocks.push_back(std::move(block));
    }
    return blocks;
}

Eigen::MatrixXd reference_product_sum(const std::vector<Eigen::MatrixXd>& blocks, Eigen::Index total_samples) {
    Eigen::MatrixXd expected = Eigen::MatrixXd::Zero(total_samples, total_samples);
    for (const Eigen::MatrixXd& block : blocks) {
        expected.noalias() += block * block.transpose();
    }
    return expected;
}

bool compare_partition(const gcta_linalg::MatrixView<double> actual, const Eigen::MatrixXd& expected,
                       Eigen::Index part_first, const std::string& label) {
    const Eigen::Index part_rows = expected.rows() - part_first;
    Eigen::Index mismatch_count = 0;
    double max_abs_diff = 0.0;
    Eigen::Index first_row = -1;
    Eigen::Index first_col = -1;
    double first_actual = 0.0;
    double first_expected = 0.0;
    for (Eigen::Index row = 0; row < part_rows; ++row) {
        for (Eigen::Index col = 0; col <= part_first + row; ++col) {
            const double expected_value = expected(part_first + row, col);
            const double actual_value = actual(row, col);
            const double abs_diff = std::abs(actual_value - expected_value);
            if (abs_diff > max_abs_diff) max_abs_diff = abs_diff;
            const double tolerance = 1e-4 + 1e-4 * std::abs(expected_value);
            if (abs_diff > tolerance) {
                if (mismatch_count == 0) {
                    first_row = row;
                    first_col = col;
                    first_actual = actual_value;
                    first_expected = expected_value;
                }
                ++mismatch_count;
            }
        }
    }
    if (mismatch_count != 0) {
        std::cerr << label << ": " << mismatch_count << " mismatches (first at (" << first_row << "," << first_col
                  << ") actual=" << first_actual << " expected=" << first_expected << "), max_abs_diff=" << max_abs_diff
                  << '\n';
        return false;
    }
    std::cout << label << ": oracle ok (max_abs_diff=" << max_abs_diff << ")\n";
    return true;
}

template <typename Callable>
void run_joined_thread(Callable&& body) {
    std::exception_ptr error;
    std::thread worker([&body, &error] {
        try {
            body();
        } catch (...) {
            error = std::current_exception();
        }
    });
    worker.join();
    if (error != nullptr) std::rethrow_exception(error);
}

std::unique_ptr<gcta_linalg::PartitionedGrmAccumulator> make_accumulator_on_new_thread(
    const gcta_linalg::ExecutionContext& context, Eigen::Index part_first, Eigen::Index part_rows,
    gcta_linalg::MatrixView<double> host_grm) {
    std::unique_ptr<gcta_linalg::PartitionedGrmAccumulator> accumulator;
    run_joined_thread([&] {
        accumulator = gcta_linalg::make_partitioned_grm_accumulator(context, part_first, part_rows, host_grm);
    });
    return accumulator;
}

bool check_fixed_queue(const std::vector<__strong id<MTLCommandQueue>>& queues,
                       const std::vector<__strong id<MTLCommandBuffer>>& command_buffers,
                       std::size_t expected_command_buffers, bool check_gpu_start_order,
                       const std::string& label) {
    if (queues.size() != expected_command_buffers || command_buffers.size() != expected_command_buffers) {
        std::cerr << label << ": expected " << expected_command_buffers << " command buffers, recorded "
                  << command_buffers.size() << '\n';
        return false;
    }
    id<MTLCommandQueue> fixed_queue = queues.empty() ? nil : queues.front();
    bool monotonic_start = true;
    double previous_start = 0.0;
    std::vector<__strong id<MTLCommandQueue>> unique_queues;
    for (std::size_t idx = 0; idx < command_buffers.size(); ++idx) {
        if ([command_buffers[idx] commandQueue] != queues[idx]) {
            std::cerr << label << ": command buffer does not belong to its creating queue\n";
            return false;
        }
        const double start_time = [command_buffers[idx] GPUStartTime];
        if (idx > 0 && start_time < previous_start) monotonic_start = false;
        previous_start = start_time;
        bool seen = false;
        for (id<MTLCommandQueue> known_queue : unique_queues) {
            if (known_queue == queues[idx]) seen = true;
        }
        if (!seen) unique_queues.push_back(queues[idx]);
    }
    if (unique_queues.size() != 1 || fixed_queue == nil) {
        std::cerr << label << ": command buffers used " << unique_queues.size()
                  << " distinct MTLCommandQueue instances, expected 1 fixed queue\n";
        return false;
    }
    if (check_gpu_start_order && !monotonic_start) {
        std::cerr << label << ": GPUStartTime regressed along a single fixed queue\n";
        return false;
    }
    std::cout << label << ": fixed queue ok (" << unique_queues.size() << " queue, " << command_buffers.size()
              << " command buffers, monotonic_start=" << (monotonic_start ? "yes" : "no") << ")\n";
    return true;
}

bool check_accumulator_fixed_queue(const std::vector<CaptureState>& captures, std::size_t expected_command_buffers,
                                   bool check_gpu_start_order, const std::string& label) {
    // MPS pipeline compilation inside an accumulate call can make the driver
    // allocate command buffers on its own internal queue on the calling thread
    // (observed on AppleParavirt virtual GPUs). Isolate the accumulator's fixed
    // queue as the single queue shared by every caller thread, then assert the
    // exact command-buffer count on that queue rather than on all queues of the
    // same class used during capture.
    if (captures.empty()) return false;
    std::vector<__strong id<MTLCommandQueue>> common_queues;
    for (id<MTLCommandQueue> queue : captures.front().queues_) {
        bool seen = false;
        for (id<MTLCommandQueue> known : common_queues) {
            if (known == queue) seen = true;
        }
        if (!seen) common_queues.push_back(queue);
    }
    for (std::size_t idx = 1; idx < captures.size(); ++idx) {
        std::vector<__strong id<MTLCommandQueue>> next_common;
        for (id<MTLCommandQueue> queue : common_queues) {
            bool present = false;
            for (id<MTLCommandQueue> other : captures[idx].queues_) {
                if (other == queue) present = true;
            }
            if (present) next_common.push_back(queue);
        }
        common_queues.swap(next_common);
    }
    if (common_queues.size() != 1) {
        std::cerr << label << ": expected 1 queue shared by all callers, found " << common_queues.size() << '\n';
        return false;
    }
    id<MTLCommandQueue> accumulator_queue = common_queues.front();
    std::vector<__strong id<MTLCommandQueue>> all_queues;
    std::vector<__strong id<MTLCommandBuffer>> all_command_buffers;
    for (const CaptureState& capture : captures) {
        for (std::size_t i = 0; i < capture.queues_.size(); ++i) {
            if (capture.queues_[i] == accumulator_queue) {
                all_queues.push_back(accumulator_queue);
                all_command_buffers.push_back(capture.command_buffers_[i]);
            }
        }
    }
    return check_fixed_queue(all_queues, all_command_buffers, expected_command_buffers, check_gpu_start_order, label);
}

bool check_sequential_thread_migration(const gcta_linalg::ExecutionContext& context, Eigen::Index part_first,
                                       bool construct_on_main, id<MTLCommandQueue> sample_queue) {
    const Eigen::Index total_samples = 1024;
    const Eigen::Index part_rows = total_samples - part_first;
    const Eigen::Index num_migrating_threads = 8;
    const Eigen::Index blocks_per_thread = 2;
    const Eigen::Index num_blocks = num_migrating_threads * blocks_per_thread;
    std::vector<Eigen::Index> widths(static_cast<std::size_t>(num_blocks), 512);
    const std::vector<Eigen::MatrixXd> blocks = make_blocks(widths, total_samples, static_cast<std::size_t>(part_first) + 7);
    const Eigen::MatrixXd expected = reference_product_sum(blocks, total_samples);

    Eigen::MatrixXd grm(part_rows, total_samples);
    grm.setConstant(SENTINEL_VALUE);
    const gcta_linalg::MatrixView<double> grm_view(grm);
    auto accumulator =
        construct_on_main ? gcta_linalg::make_partitioned_grm_accumulator(context, part_first, part_rows, grm_view)
                          : make_accumulator_on_new_thread(context, part_first, part_rows, grm_view);

    const std::string label = "sequential migration part_first=" + std::to_string(part_first);
    bool oracle_ok = true;
    bool queue_ok = true;
    {
        CommandBufferSwizzleGuard guard(sample_queue);
        std::vector<CaptureState> per_thread(static_cast<std::size_t>(num_migrating_threads));
        for (Eigen::Index thread_idx = 0; thread_idx < num_migrating_threads; ++thread_idx) {
            run_joined_thread([&] {
                CaptureScope scope(per_thread[static_cast<std::size_t>(thread_idx)]);
                for (Eigen::Index offset = 0; offset < blocks_per_thread; ++offset) {
                    const Eigen::Index block_idx = thread_idx * blocks_per_thread + offset;
                    accumulator->accumulate(
                        gcta_linalg::ConstMatrixView<double>(blocks[static_cast<std::size_t>(block_idx)]));
                }
            });
        }
        run_joined_thread([&] { accumulator->finish(grm_view); });

        oracle_ok = compare_partition(grm_view, expected, part_first, label);

        queue_ok = check_accumulator_fixed_queue(per_thread, static_cast<std::size_t>(num_blocks), true, label);
    }
    accumulator.reset();
    return oracle_ok && queue_ok;
}

bool run_concurrent_rounds(const gcta_linalg::ExecutionContext& context, Eigen::Index total_samples,
                           Eigen::Index part_first, const std::vector<Eigen::Index>& widths, int num_rounds,
                           std::size_t seed_base, const std::string& label, id<MTLCommandQueue> sample_queue) {
    const Eigen::Index part_rows = total_samples - part_first;
    const std::size_t num_callers = 8;
    const std::size_t num_blocks = widths.size();
    const std::size_t blocks_per_caller = num_blocks / num_callers;
    const std::vector<Eigen::MatrixXd> blocks = make_blocks(widths, total_samples, seed_base);

    for (int round = 0; round < num_rounds; ++round) {
        const Eigen::MatrixXd expected = reference_product_sum(blocks, total_samples);
        Eigen::MatrixXd grm(part_rows, total_samples);
        grm.setConstant(SENTINEL_VALUE);
        const gcta_linalg::MatrixView<double> grm_view(grm);
        auto accumulator =
            make_accumulator_on_new_thread(context, part_first, part_rows, grm_view);

        std::vector<CaptureState> per_caller(num_callers);
        std::vector<std::exception_ptr> errors(num_callers);
        {
            CommandBufferSwizzleGuard guard(sample_queue);
            std::atomic<std::size_t> ready_count{0};
            std::atomic<bool> start_flag{false};
            std::vector<std::thread> workers;
            workers.reserve(num_callers);
            for (std::size_t caller_idx = 0; caller_idx < num_callers; ++caller_idx) {
                workers.emplace_back([&, caller_idx] {
                    try {
                        ready_count.fetch_add(1, std::memory_order_release);
                        while (!start_flag.load(std::memory_order_acquire)) {
                            std::this_thread::yield();
                        }
                        CaptureScope scope(per_caller[caller_idx]);
                        for (std::size_t block_offset = 0; block_offset < blocks_per_caller; ++block_offset) {
                            const std::size_t block_idx = caller_idx + block_offset * num_callers;
                            accumulator->accumulate(gcta_linalg::ConstMatrixView<double>(blocks[block_idx]));
                        }
                    } catch (...) {
                        errors[caller_idx] = std::current_exception();
                    }
                });
            }
            while (ready_count.load(std::memory_order_acquire) < num_callers) {
                std::this_thread::yield();
            }
            start_flag.store(true, std::memory_order_release);
            for (std::thread& worker : workers) {
                worker.join();
            }
            run_joined_thread([&] { accumulator->finish(grm_view); });
            for (std::size_t caller_idx = 0; caller_idx < num_callers; ++caller_idx) {
                if (errors[caller_idx] != nullptr) std::rethrow_exception(errors[caller_idx]);
            }

            const std::string round_label = label + " round=" + std::to_string(round);
            if (!compare_partition(grm_view, expected, part_first, round_label)) return false;
            if (!check_accumulator_fixed_queue(per_caller, num_blocks, false, round_label)) return false;
        }
        accumulator.reset();
    }
    return true;
}

bool check_shared_concurrent_accumulate(const gcta_linalg::ExecutionContext& context, Eigen::Index part_first,
                                        id<MTLCommandQueue> sample_queue) {
    // Constant width first: slot/kernel caches stay warm, isolating slot and
    // queue races on grm_buf_ without MPS dimension-assert aborts hiding them.
    const std::vector<Eigen::Index> constant_widths(96, 256);
    if (!run_concurrent_rounds(context, 256, part_first, constant_widths, 2, 9000,
                               "shared concurrent constant-width part_first=" + std::to_string(part_first),
                               sample_queue)) {
        return false;
    }

    // Varying widths exercise shared kernel-cache and slot-descriptor rebuilds.
    const std::vector<Eigen::Index> width_pattern = {128, 192, 96, 224, 160, 112, 208, 144};
    std::vector<Eigen::Index> varying_widths;
    const std::size_t num_varying_blocks = 64;
    varying_widths.reserve(num_varying_blocks);
    for (std::size_t idx = 0; idx < num_varying_blocks; ++idx) {
        varying_widths.push_back(width_pattern[(idx * 3 + static_cast<std::size_t>(part_first)) % width_pattern.size()]);
    }
    return run_concurrent_rounds(context, 320, part_first, varying_widths, 2, 19000,
                                 "shared concurrent varying-width part_first=" + std::to_string(part_first),
                                 sample_queue);
}

} // namespace

int main() {
    gcta_linalg::ExecutionContext context;
    context.backend = gcta_linalg::BackendKind::Metal;
    context.device_id = 0;
    context.num_threads = 1;
    if (const int init_exit_code = metal_test::require_metal_ctest_backend(context)) return init_exit_code;

    try {
        id<MTLDevice> device = MTLCreateSystemDefaultDevice();
        id<MTLCommandQueue> sample_queue = [device newCommandQueue];
        if (!check_sequential_thread_migration(context, 0, true, sample_queue)) return 1;
        if (!check_sequential_thread_migration(context, 211, false, sample_queue)) return 2;
        if (!check_shared_concurrent_accumulate(context, 0, sample_queue)) return 3;
        if (!check_shared_concurrent_accumulate(context, 97, sample_queue)) return 4;
    } catch (const std::exception& error) {
        std::cerr << "Metal partitioned thread test threw: " << error.what() << '\n';
        return 1;
    } catch (...) {
        std::cerr << "Metal partitioned thread test threw an unknown exception\n";
        return 1;
    }

    std::cout << "linalg_metal_partitioned_threads_test: all checks passed\n";
    return 0;
}
