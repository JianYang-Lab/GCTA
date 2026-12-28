// Check runtime backend dispatch in gcta::linalg: unknown backends and negative
// thread counts fail loudly, and the CPU backend serves every operator. The
// contract of a device backend that is not built lives in that backend's stub
// test under tests/backend/<backend>/.
#include "BackendHooks.h"
#include "linalg/Buffer.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "linalg/GrmConstruction.h"
#include "linalg/LdWindow.h"
#include "linalg/MakeSymmetric.h"
#include "linalg/PartitionedGrmAccumulator.h"
#include "linalg/Syrk.h"
#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

template <typename Exception, typename Callable>
bool throws(const Callable& callable) {
    try {
        callable();
    } catch (const Exception&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

// Valid shapes, mismatched shapes and LP64-overflowing strides must all yield
// std::invalid_argument when the context itself is invalid: context validation
// runs before shape checks, stride narrowing and any backend entry point.
template <typename Scalar>
bool product_context_checked_before_shapes(const gcta_linalg::ExecutionContext& context) {
    gcta_linalg::Buffer<Scalar> lhs(2, 3);
    gcta_linalg::Buffer<Scalar> rhs(3, 4);
    gcta_linalg::Buffer<Scalar> mismatched_rhs(4, 4);
    gcta_linalg::Buffer<Scalar> output(2, 4);
    gcta_linalg::Buffer<Scalar> square_output(2, 2);
    lhs.view().map().setZero();
    rhs.view().map().setZero();
    mismatched_rhs.view().map().setZero();
    output.view().map().setZero();
    square_output.view().map().setZero();

    alignas(Scalar) Scalar fake_storage[4] = {};
    const Eigen::Index huge_stride = static_cast<Eigen::Index>(1) << 31;
    const gcta_linalg::ConstMatrixView<Scalar> wide_input(fake_storage, 2, 3, huge_stride);
    const gcta_linalg::MatrixView<Scalar> wide_gemm_output(fake_storage, 2, 4, huge_stride);
    const gcta_linalg::MatrixView<Scalar> wide_square_output(fake_storage, 2, 2, huge_stride);

    return throws<std::invalid_argument>([&] {
               gcta_linalg::gemm(context, lhs.const_view(), rhs.const_view(), output.view());
           }) &&
           throws<std::invalid_argument>([&] {
               gcta_linalg::syrk_lower(context, lhs.const_view(), square_output.view());
           }) &&
           throws<std::invalid_argument>([&] {
               gcta_linalg::gemm(context, lhs.const_view(), mismatched_rhs.const_view(), output.view());
           }) &&
           throws<std::invalid_argument>([&] {
               gcta_linalg::syrk_lower(context, lhs.const_view(), output.view());
           }) &&
           throws<std::invalid_argument>([&] {
               gcta_linalg::gemm(context, wide_input, rhs.const_view(), wide_gemm_output);
           }) &&
           throws<std::invalid_argument>([&] {
               gcta_linalg::syrk_lower(context, wide_input, wide_square_output);
           });
}

bool product_context_checked_for_both_precisions(const gcta_linalg::ExecutionContext& context) {
    return product_context_checked_before_shapes<float>(context) &&
           product_context_checked_before_shapes<double>(context);
}

// Borrows no heap block of the claimed extent: m_storage resizes to zero
// elements so data() is a null pointer while rows() and cols() report the
// requested Eigen::Index extents. Dereferencing data() faults immediately.
template <typename Scalar>
class FakeDenseMatrix : public Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> {
  public:
    FakeDenseMatrix(Eigen::Index rows, Eigen::Index cols) {
        this->m_storage.resize(0, rows, cols);
    }
};

Eigen::Index int_limit_plus_one() {
    return static_cast<Eigen::Index>(std::numeric_limits<int>::max()) + 1;
}

Eigen::Index int_wrap_to_zero() {
    return static_cast<Eigen::Index>(1) << 32;
}

const double* unmapped_double_ptr() {
    return reinterpret_cast<const double*>(static_cast<std::uintptr_t>(1));
}

double* unmapped_mutable_double_ptr() {
    return reinterpret_cast<double*>(static_cast<std::uintptr_t>(1));
}

bool check_cpu_ld_index_overflow() {
    const gcta_linalg::ExecutionContext context;
    const gcta_linalg::ConstMatrixView<double> empty_next(nullptr, 0, 0, 0);
    bool ok = true;

    // Public dispatch accepts these shapes (band_sizes only scales with cols),
    // so every rejection comes from the CPU kernel before touching data().
    for (const Eigen::Index huge_rows : {int_limit_plus_one(), int_wrap_to_zero()}) {
        const gcta_linalg::ConstMatrixView<double> current(unmapped_double_ptr(), huge_rows, 1, huge_rows);
        int consumer_calls = 0;
        if (!throws<std::overflow_error>([&] {
                gcta_linalg::compute_ld_window(context, current, empty_next, 1.0, {1},
                                               [&](int, int, int, int, const float*, const float*) {
                                                   ++consumer_calls;
                                               });
            }) ||
            consumer_calls != 0) {
            std::cerr << "CPU compute_ld_window accepted current.rows=" << huge_rows << '\n';
            ok = false;
        }
    }

    // current.cols above INT_MAX (beyond band_sizes' allocatable size in a
    // non-allocating test) reaches cpu::compute_ld_window directly.
    for (const Eigen::Index huge_cols : {int_limit_plus_one(), int_wrap_to_zero()}) {
        const gcta_linalg::ConstMatrixView<double> current(unmapped_double_ptr(), 4, huge_cols, 4);
        int consumer_calls = 0;
        if (!throws<std::overflow_error>([&] {
                gcta_linalg::cpu::compute_ld_window(
                    context, current, empty_next, 1.0, {1},
                    [&](int, int, int, int, const float*, const float*) { ++consumer_calls; });
            }) ||
            consumer_calls != 0) {
            std::cerr << "cpu::compute_ld_window accepted current.cols=" << huge_cols << '\n';
            ok = false;
        }
    }

    {
        const gcta_linalg::ConstMatrixView<double> wide_stride(unmapped_double_ptr(), 4, 2, int_limit_plus_one());
        int consumer_calls = 0;
        if (!throws<std::overflow_error>([&] {
                gcta_linalg::compute_ld_window(context, wide_stride, empty_next, 1.0, {3, 3},
                                               [&](int, int, int, int, const float*, const float*) {
                                                   ++consumer_calls;
                                               });
            }) ||
            consumer_calls != 0) {
            std::cerr << "CPU compute_ld_window accepted current.outer_stride above INT_MAX\n";
            ok = false;
        }
    }

    // next.cols and next.outer_stride overflow while current is a real 4x2
    // window; public dispatch's shape checks all pass.
    const Eigen::MatrixXd current_real = Eigen::MatrixXd::Identity(4, 4).leftCols(2) * 0.5 + Eigen::MatrixXd::Ones(4, 2);
    for (const Eigen::Index huge_next_cols : {int_limit_plus_one(), int_wrap_to_zero()}) {
        const gcta_linalg::ConstMatrixView<double> huge_next(unmapped_double_ptr(), 4, huge_next_cols, 4);
        int consumer_calls = 0;
        if (!throws<std::overflow_error>([&] {
                gcta_linalg::compute_ld_window(context, gcta_linalg::ConstMatrixView<double>(current_real), huge_next, 1.0,
                                               {6, 6}, [&](int, int, int, int, const float*, const float*) {
                                                   ++consumer_calls;
                                               });
            }) ||
            consumer_calls != 0) {
            std::cerr << "CPU compute_ld_window accepted next.cols=" << huge_next_cols << '\n';
            ok = false;
        }
    }
    {
        const gcta_linalg::ConstMatrixView<double> wide_next(unmapped_double_ptr(), 4, 2, int_limit_plus_one());
        int consumer_calls = 0;
        if (!throws<std::overflow_error>([&] {
                gcta_linalg::compute_ld_window(context, gcta_linalg::ConstMatrixView<double>(current_real), wide_next, 1.0,
                                               {6, 6}, [&](int, int, int, int, const float*, const float*) {
                                                   ++consumer_calls;
                                               });
            }) ||
            consumer_calls != 0) {
            std::cerr << "CPU compute_ld_window accepted next.outer_stride above INT_MAX\n";
            ok = false;
        }
    }

    // Legal INT_MAX row boundary with zero columns still returns empty, and a
    // padded normal window keeps exact BLAS results through checked narrowing.
    {
        int consumer_calls = 0;
        gcta_linalg::compute_ld_window(context,
                                       gcta_linalg::ConstMatrixView<double>(nullptr, std::numeric_limits<int>::max(), 0,
                                                                            std::numeric_limits<int>::max()),
                                       empty_next, 1.0, {},
                                       [&](int, int, int, int, const float*, const float*) { ++consumer_calls; });
        if (consumer_calls != 0) {
            std::cerr << "CPU compute_ld_window emitted strips for zero-column INT_MAX-row window\n";
            ok = false;
        }
    }
    {
        Eigen::MatrixXd padded_cur = Eigen::MatrixXd::Constant(8, 5, -99.0);
        Eigen::MatrixXd padded_next = Eigen::MatrixXd::Constant(9, 3, -88.0);
        for (Eigen::Index col = 0; col < 5; ++col) {
            for (Eigen::Index row = 0; row < 6; ++row) {
                padded_cur(row, col) = 0.1 * static_cast<double>(1 + row + 3 * col);
            }
        }
        for (Eigen::Index col = 0; col < 3; ++col) {
            for (Eigen::Index row = 0; row < 6; ++row) {
                padded_next(row, col) = -0.2 * static_cast<double>(2 + row + 2 * col);
            }
        }
        const gcta_linalg::ConstMatrixView<double> cur_view(padded_cur.data(), 6, 5, 8);
        const gcta_linalg::ConstMatrixView<double> next_view(padded_next.data(), 6, 3, 9);
        const std::vector<uint32_t> bands = {6, 6, 4, 2, 1};
        const double alpha = 0.25;
        const auto cur_map = cur_view.map();
        const auto next_map = next_view.map();
        bool values_ok = true;
        gcta_linalg::compute_ld_window(
            context, cur_view, next_view, alpha, bands,
            [&](int row_start, int block_rows, int stride, int need, const float* within, const float* cross) {
                if (stride != 5 - row_start) values_ok = false;
                int expected_need = 0;
                for (int col = 0; col < block_rows; ++col) {
                    const Eigen::Index marker = static_cast<Eigen::Index>(row_start + col);
                    const uint32_t inside = static_cast<uint32_t>(5 - marker);
                    if (bands[static_cast<std::size_t>(marker)] > inside) {
                        const uint32_t extra = bands[static_cast<std::size_t>(marker)] - inside;
                        expected_need = std::max(expected_need, static_cast<int>(std::min<uint32_t>(extra, 3)));
                    }
                    for (int row_offset = col; row_offset < stride; ++row_offset) {
                        const Eigen::Index other = static_cast<Eigen::Index>(row_start + row_offset);
                        const double expected = alpha * cur_map.col(other).dot(cur_map.col(marker));
                        const float actual = within[col * stride + row_offset];
                        if (std::abs(static_cast<double>(actual) - expected) > 1e-5) values_ok = false;
                    }
                }
                if (need != expected_need) values_ok = false;
                if (need > 0) {
                    for (int col = 0; col < block_rows; ++col) {
                        const Eigen::Index marker = static_cast<Eigen::Index>(row_start + col);
                        for (int k = 0; k < need; ++k) {
                            const double expected = alpha * next_map.col(k).dot(cur_map.col(marker));
                            const float actual = cross[col * need + k];
                            if (std::abs(static_cast<double>(actual) - expected) > 1e-5) values_ok = false;
                        }
                    }
                }
            });
        if (!values_ok) {
            std::cerr << "CPU compute_ld_window padded normal result mismatch\n";
            ok = false;
        }
    }
    return ok;
}

bool check_cpu_cholesky_index_overflow() {
    const gcta_linalg::ExecutionContext context;
    bool ok = true;
    double logdet = -42.0;

    // Direct cpu::cholesky_inverse on a non-square fake matrix whose single
    // diagonal element would read data()[0] before potrf.
    {
        FakeDenseMatrix<double> wide(1, int_limit_plus_one());
        if (!throws<std::overflow_error>([&] { (void)gcta_linalg::cpu::cholesky_inverse(context, wide, logdet); }) ||
            logdet != -42.0) {
            std::cerr << "cpu::cholesky_inverse accepted matrix.cols above INT_MAX\n";
            ok = false;
        }
        FakeDenseMatrix<double> wrap_cols(4, int_wrap_to_zero());
        if (!throws<std::overflow_error>([&] { (void)gcta_linalg::cpu::cholesky_inverse(context, wrap_cols, logdet); }) ||
            logdet != -42.0) {
            std::cerr << "cpu::cholesky_inverse accepted matrix.cols wrapping to zero\n";
            ok = false;
        }
    }

    // Public dispatch requires square matrices; a square fake above INT_MAX
    // passes that shape check and is rejected before matrix.diagonal() runs.
    // (Keep fake rows * cols within int64_t because Eigen's destructor passes
    // that product to conditional_aligned_delete_auto.)
    {
        FakeDenseMatrix<double> square(int_limit_plus_one(), int_limit_plus_one());
        if (!throws<std::overflow_error>([&] { (void)gcta_linalg::cholesky_inverse(context, square, logdet); }) ||
            logdet != -42.0) {
            std::cerr << "public cholesky_inverse accepted huge square matrix\n";
            ok = false;
        }
    }

    // Zero-row fast path is unchanged (returns true, logdet = 0).
    {
        FakeDenseMatrix<double> empty_rows(0, int_limit_plus_one());
        double empty_logdet = 1.0;
        if (!gcta_linalg::cpu::cholesky_inverse(context, empty_rows, empty_logdet) || empty_logdet != 0.0) {
            std::cerr << "cpu::cholesky_inverse changed zero-row behavior\n";
            ok = false;
        }
    }
    return ok;
}

bool check_partition_sum_overflow() {
    bool ok = true;
    const Eigen::Index max_index = std::numeric_limits<Eigen::Index>::max();
    const gcta_linalg::MatrixView<double> host_view(unmapped_mutable_double_ptr(), 6, 123, 6);
    const gcta_linalg::ExecutionContext context;

    for (const auto& bounds : {std::pair<Eigen::Index, Eigen::Index>{max_index - 5, 6},
                               {max_index, 1},
                               {max_index, max_index},
                               {1, max_index}}) {
        if (!throws<std::overflow_error>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(context, bounds.first, bounds.second, host_view);
            })) {
            std::cerr << "make_partitioned_grm_accumulator accepted overflowing part_first + part_rows\n";
            ok = false;
        }
    }

    // Exact sum == Eigen::Index max must not trip the addition guard: shape
    // mismatch (not overflow) still raises std::invalid_argument.
    {
        const gcta_linalg::MatrixView<double> narrow_host(unmapped_mutable_double_ptr(), 5, 123, 5);
        if (!throws<std::invalid_argument>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(context, max_index - 5, 5, narrow_host);
            })) {
            std::cerr << "make_partitioned_grm_accumulator misclassified exact Eigen::Index max sum\n";
            ok = false;
        }
    }

    // Existing argument checks keep priority over the addition check.
    {
        gcta_linalg::ExecutionContext bad_threads;
        bad_threads.num_threads = -1;
        if (!throws<std::invalid_argument>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(bad_threads, max_index, 1, host_view);
            }) ||
            !throws<std::invalid_argument>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(context, -1, max_index, host_view);
            })) {
            std::cerr << "make_partitioned_grm_accumulator changed argument error priority\n";
            ok = false;
        }
    }
    return ok;
}

bool check_grm_block_size_policy() {
    for (const int num_threads : {0, 1, 4}) {
        gcta_linalg::ExecutionContext cpu_context;
        cpu_context.backend = gcta_linalg::BackendKind::Cpu;
        cpu_context.num_threads = num_threads;
        cpu_context.device_id = -1; // CPU ignores device_id
        if (gcta_linalg::partitioned_grm_marker_block_size(cpu_context) != 128) {
            std::cerr << "CPU partitioned GRM marker block size is not 128\n";
            return false;
        }
    }
    // Pure batch-width policy: device builds report 1024 without querying or
    // requiring a device, including when the backend is a stub in this binary.
    for (const auto backend : {gcta_linalg::BackendKind::Cuda, gcta_linalg::BackendKind::Metal}) {
        gcta_linalg::ExecutionContext gpu_context;
        gpu_context.backend = backend;
        gpu_context.device_id = 2;
        if (gcta_linalg::partitioned_grm_marker_block_size(gpu_context) != 1024) {
            std::cerr << "GPU partitioned GRM marker block size is not 1024\n";
            return false;
        }
    }
    gcta_linalg::ExecutionContext unknown_context;
    unknown_context.backend = static_cast<gcta_linalg::BackendKind>(99);
    if (!throws<std::invalid_argument>([&] {
            (void)gcta_linalg::partitioned_grm_marker_block_size(unknown_context);
        })) {
        std::cerr << "partitioned_grm_marker_block_size accepted an unknown backend\n";
        return false;
    }
    return true;
}

bool check_gram_product_cpu_and_errors() {
    const Eigen::Index order = 6;
    const Eigen::Index inner = 9;
    const Eigen::Index padded_rows = order + 3;
    const float pad_sentinel = -999.25f;
    Eigen::MatrixXf padded_input = Eigen::MatrixXf::Constant(padded_rows, inner, -555.0f);
    for (Eigen::Index col = 0; col < inner; ++col) {
        for (Eigen::Index row = 0; row < order; ++row) {
            padded_input(row, col) = 0.125f * static_cast<float>((row * 7 + col * 3) % 13) - 0.75f;
        }
    }
    const Eigen::MatrixXf input_copy = padded_input;
    const gcta_linalg::ConstMatrixView<float> input_view(padded_input.data(), order, inner,
                                                         padded_input.outerStride());
    const gcta_linalg::ExecutionContext cpu_context;

    // Reference full product through the exact gemm call legacy CPU GRMBuilder used.
    Eigen::MatrixXf gemm_reference(order, order);
    gcta_linalg::gemm<float>(cpu_context, input_view, input_view, gcta_linalg::MatrixView<float>(gemm_reference),
                             gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes);

    for (const auto mode : {gcta_linalg::GramOutput::LowerTriangle, gcta_linalg::GramOutput::FullMatrix}) {
        Eigen::MatrixXf padded_output = Eigen::MatrixXf::Constant(padded_rows, order, pad_sentinel);
        gcta_linalg::gram_product(
            cpu_context, input_view,
            gcta_linalg::MatrixView<float>(padded_output.data(), order, order, padded_output.outerStride()), mode);
        // CPU evaluates full gemm in both modes (documented contract): both
        // triangles match gemm_reference bitwise, which also proves
        // LowerTriangle did not route to SYRK (SYRK never writes strict upper).
        for (Eigen::Index col = 0; col < order; ++col) {
            for (Eigen::Index row = 0; row < order; ++row) {
                if (std::memcmp(&padded_output(row, col), &gemm_reference(row, col), sizeof(float)) != 0) {
                    std::cerr << "CPU gram_product differs bitwise from legacy gemm\n";
                    return false;
                }
            }
            for (Eigen::Index row = order; row < padded_rows; ++row) {
                if (padded_output(row, col) != pad_sentinel) {
                    std::cerr << "CPU gram_product wrote past output outer stride\n";
                    return false;
                }
            }
        }
    }
    if (std::memcmp(padded_input.data(), input_copy.data(), input_copy.size() * sizeof(float)) != 0) {
        std::cerr << "gram_product modified its input matrix\n";
        return false;
    }

    // Shape rejection on CPU for both modes.
    Eigen::MatrixXf bad_shape(order, order + 1);
    bad_shape.setZero();
    for (const auto mode : {gcta_linalg::GramOutput::LowerTriangle, gcta_linalg::GramOutput::FullMatrix}) {
        if (!throws<std::invalid_argument>([&] {
                gcta_linalg::gram_product(cpu_context, input_view, gcta_linalg::MatrixView<float>(bad_shape), mode);
            })) {
            std::cerr << "CPU gram_product accepted a non-matching square output\n";
            return false;
        }
    }

    // Context validation priority: num_threads before device_id before shape
    // and before backend/stub dispatch, for every backend kind.
    for (const auto backend : {gcta_linalg::BackendKind::Cpu, gcta_linalg::BackendKind::Cuda,
                               gcta_linalg::BackendKind::Metal, static_cast<gcta_linalg::BackendKind>(99)}) {
        for (const int device_id : {0, -1}) {
            gcta_linalg::ExecutionContext bad_threads;
            bad_threads.backend = backend;
            bad_threads.num_threads = -1;
            bad_threads.device_id = device_id;
            for (const auto mode : {gcta_linalg::GramOutput::LowerTriangle, gcta_linalg::GramOutput::FullMatrix}) {
                if (!throws<std::invalid_argument>([&] {
                        gcta_linalg::gram_product(bad_threads, input_view,
                                                  gcta_linalg::MatrixView<float>(bad_shape), mode);
                    })) {
                    std::cerr << "gram_product did not prioritize negative num_threads\n";
                    return false;
                }
            }
        }
    }
    for (const auto backend : {gcta_linalg::BackendKind::Cuda, gcta_linalg::BackendKind::Metal}) {
        gcta_linalg::ExecutionContext neg_device;
        neg_device.backend = backend;
        neg_device.device_id = -1;
        for (const auto mode : {gcta_linalg::GramOutput::LowerTriangle, gcta_linalg::GramOutput::FullMatrix}) {
            if (!throws<std::invalid_argument>([&] {
                    gcta_linalg::gram_product(neg_device, input_view, gcta_linalg::MatrixView<float>(bad_shape), mode);
                })) {
                std::cerr << "gram_product did not reject negative GPU device_id before shape checks\n";
                return false;
            }
        }
    }
    gcta_linalg::ExecutionContext unknown_backend;
    unknown_backend.backend = static_cast<gcta_linalg::BackendKind>(99);
    Eigen::MatrixXf valid_output = Eigen::MatrixXf::Zero(order, order);
    for (const auto mode : {gcta_linalg::GramOutput::LowerTriangle, gcta_linalg::GramOutput::FullMatrix}) {
        if (!throws<std::invalid_argument>([&] {
                gcta_linalg::gram_product(unknown_backend, input_view, gcta_linalg::MatrixView<float>(valid_output),
                                          mode);
            })) {
            std::cerr << "gram_product accepted an unknown backend\n";
            return false;
        }
    }
    return true;
}

} // namespace

int main() {
    gcta_linalg::Buffer<float> lhs_f(2, 2);
    gcta_linalg::Buffer<float> rhs_f(2, 2);
    gcta_linalg::Buffer<float> out_f(2, 2);
    gcta_linalg::Buffer<double> lhs_d(2, 2);
    gcta_linalg::Buffer<double> rhs_d(2, 2);
    gcta_linalg::Buffer<double> out_d(2, 2);
    lhs_f.view().map().setIdentity();
    rhs_f.view().map().setIdentity();
    out_f.view().map().setZero();
    lhs_d.view().map().setIdentity();
    rhs_d.view().map().setIdentity();
    out_d.view().map().setZero();

    // require_backend is what a command calls before creating its output: the
    // CPU backend always passes and an unknown backend fails loudly. CPU has
    // no operator-layer device name, and device_name rejects unknown backends.
    {
        gcta_linalg::require_backend(gcta_linalg::ExecutionContext{});
        gcta_linalg::ExecutionContext invalid_backend;
        invalid_backend.backend = static_cast<gcta_linalg::BackendKind>(99);
        if (!throws<std::invalid_argument>([&] { gcta_linalg::require_backend(invalid_backend); }) ||
            !gcta_linalg::device_name(gcta_linalg::ExecutionContext{}).empty() ||
            !throws<std::invalid_argument>([&] { (void)gcta_linalg::device_name(invalid_backend); })) {
            std::cerr << "require_backend or device_name rejected/accepted an unexpected context\n";
            return 13;
        }
    }

    // Negative num_threads is rejected by make_symmetric before dispatching (both precisions).
    {
        gcta_linalg::ExecutionContext bad_threads;
        bad_threads.num_threads = -1;
        if (!throws<std::invalid_argument>([&] {
                Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(1, 1);
                Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(1, 1);
                Eigen::VectorXf diag = Eigen::VectorXf::Ones(1);
                (void)gcta_linalg::make_symmetric(bad_threads, std::move(packed), std::move(cross), std::move(diag));
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXd packed = Eigen::MatrixXd::Zero(1, 1);
                Eigen::MatrixXd cross = Eigen::MatrixXd::Zero(1, 1);
                Eigen::VectorXd diag = Eigen::VectorXd::Ones(1);
                (void)gcta_linalg::make_symmetric(bad_threads, std::move(packed), std::move(cross), std::move(diag));
            })) {
            std::cerr << "make_symmetric accepted negative num_threads\n";
            return 1;
        }
    }

    // gemm and syrk_lower reject negative num_threads before any backend runs
    // (including stubs and Metal FP64), on every backend and unknown backends.
    {
        for (const auto backend : {gcta_linalg::BackendKind::Cpu, gcta_linalg::BackendKind::Cuda,
                                   gcta_linalg::BackendKind::Metal, static_cast<gcta_linalg::BackendKind>(99)}) {
            gcta_linalg::ExecutionContext context;
            context.backend = backend;
            context.num_threads = -1;
            if (!product_context_checked_for_both_precisions(context)) {
                std::cerr << "gemm/syrk_lower did not prioritize negative num_threads on backend "
                          << static_cast<int>(backend) << '\n';
                return 16;
            }
        }
    }

    // A negative device_id is rejected with std::invalid_argument on GPU
    // backends (real or stub, FP32 or FP64) before device queries, shape or
    // stride errors; CPU ignores device_id and keeps computing.
    {
        for (const auto backend : {gcta_linalg::BackendKind::Cuda, gcta_linalg::BackendKind::Metal}) {
            gcta_linalg::ExecutionContext neg_device;
            neg_device.backend = backend;
            neg_device.device_id = -1;
            if (!product_context_checked_for_both_precisions(neg_device)) {
                std::cerr << "gemm/syrk_lower did not reject negative GPU device_id on backend "
                          << static_cast<int>(backend) << '\n';
                return 17;
            }
            neg_device.num_threads = -1;
            if (!product_context_checked_for_both_precisions(neg_device)) {
                std::cerr << "gemm/syrk_lower mishandled combined negative num_threads and device_id on backend "
                          << static_cast<int>(backend) << '\n';
                return 18;
            }
        }

        gcta_linalg::ExecutionContext cpu_default;
        cpu_default.num_threads = 1;
        gcta_linalg::ExecutionContext cpu_neg_device = cpu_default;
        cpu_neg_device.device_id = -1;
        gcta_linalg::Buffer<float> lhs_f_small(2, 3);
        gcta_linalg::Buffer<float> rhs_f_small(3, 2);
        gcta_linalg::Buffer<float> gemm_f_expected(2, 2);
        gcta_linalg::Buffer<float> gemm_f_actual(2, 2);
        gcta_linalg::Buffer<float> syrk_f_expected(2, 2);
        gcta_linalg::Buffer<float> syrk_f_actual(2, 2);
        gcta_linalg::Buffer<double> lhs_d_small(2, 3);
        gcta_linalg::Buffer<double> rhs_d_small(3, 2);
        gcta_linalg::Buffer<double> gemm_d_expected(2, 2);
        gcta_linalg::Buffer<double> gemm_d_actual(2, 2);
        gcta_linalg::Buffer<double> syrk_d_expected(2, 2);
        gcta_linalg::Buffer<double> syrk_d_actual(2, 2);
        for (Eigen::Index col = 0; col < 3; ++col) {
            for (Eigen::Index row = 0; row < 2; ++row) {
                lhs_f_small.view()(row, col) = static_cast<float>(row + 2 * col + 1);
                lhs_d_small.view()(row, col) = static_cast<double>(row + 2 * col + 1);
            }
        }
        for (Eigen::Index col = 0; col < 2; ++col) {
            for (Eigen::Index row = 0; row < 3; ++row) {
                rhs_f_small.view()(row, col) = static_cast<float>(row - col + 2);
                rhs_d_small.view()(row, col) = static_cast<double>(row - col + 2);
            }
        }
        gcta_linalg::gemm(cpu_default, lhs_f_small.const_view(), rhs_f_small.const_view(), gemm_f_expected.view());
        gcta_linalg::gemm(cpu_neg_device, lhs_f_small.const_view(), rhs_f_small.const_view(), gemm_f_actual.view());
        gcta_linalg::syrk_lower(cpu_default, lhs_f_small.const_view(), syrk_f_expected.view());
        gcta_linalg::syrk_lower(cpu_neg_device, lhs_f_small.const_view(), syrk_f_actual.view());
        gcta_linalg::gemm(cpu_default, lhs_d_small.const_view(), rhs_d_small.const_view(), gemm_d_expected.view());
        gcta_linalg::gemm(cpu_neg_device, lhs_d_small.const_view(), rhs_d_small.const_view(), gemm_d_actual.view());
        gcta_linalg::syrk_lower(cpu_default, lhs_d_small.const_view(), syrk_d_expected.view());
        gcta_linalg::syrk_lower(cpu_neg_device, lhs_d_small.const_view(), syrk_d_actual.view());

        bool cpu_results_match = true;
        for (Eigen::Index col = 0; col < 2; ++col) {
            for (Eigen::Index row = 0; row < 2; ++row) {
                cpu_results_match = cpu_results_match &&
                                    gemm_f_expected.view()(row, col) == gemm_f_actual.view()(row, col) &&
                                    gemm_d_expected.view()(row, col) == gemm_d_actual.view()(row, col);
            }
        }
        // SYRK updates only the lower triangle; compare that triangle.
        for (Eigen::Index col = 0; col < 2; ++col) {
            for (Eigen::Index row = col; row < 2; ++row) {
                cpu_results_match = cpu_results_match &&
                                    syrk_f_expected.view()(row, col) == syrk_f_actual.view()(row, col) &&
                                    syrk_d_expected.view()(row, col) == syrk_d_actual.view()(row, col);
            }
        }
        if (!cpu_results_match) {
            std::cerr << "CPU gemm/syrk_lower did not preserve results with negative device_id\n";
            return 19;
        }
    }

    // Invalid BackendKind values fail loudly for all three operators in both precisions.
    {
        gcta_linalg::ExecutionContext invalid_backend;
        invalid_backend.backend = static_cast<gcta_linalg::BackendKind>(99);
        if (!throws<std::invalid_argument>([&] {
                gcta_linalg::gemm(invalid_backend, gcta_linalg::ConstMatrixView<float>(lhs_f.view()),
                                  gcta_linalg::ConstMatrixView<float>(rhs_f.view()), out_f.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::gemm(invalid_backend, gcta_linalg::ConstMatrixView<double>(lhs_d.view()),
                                  gcta_linalg::ConstMatrixView<double>(rhs_d.view()), out_d.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::syrk_lower(invalid_backend, gcta_linalg::ConstMatrixView<float>(lhs_f.view()),
                                        out_f.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::syrk_lower(invalid_backend, gcta_linalg::ConstMatrixView<double>(lhs_d.view()),
                                        out_d.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(1, 1);
                Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(1, 1);
                Eigen::VectorXf diag = Eigen::VectorXf::Ones(1);
                (void)gcta_linalg::make_symmetric(invalid_backend, std::move(packed), std::move(cross),
                                                  std::move(diag));
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXd packed = Eigen::MatrixXd::Zero(1, 1);
                Eigen::MatrixXd cross = Eigen::MatrixXd::Zero(1, 1);
                Eigen::VectorXd diag = Eigen::VectorXd::Ones(1);
                (void)gcta_linalg::make_symmetric(invalid_backend, std::move(packed), std::move(cross),
                                                  std::move(diag));
            }) ||
            !throws<std::invalid_argument>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(invalid_backend, 0, 2, out_d.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXd spd = Eigen::MatrixXd::Identity(2, 2);
                double logdet = 0.0;
                (void)gcta_linalg::cholesky_inverse(invalid_backend, spd, logdet);
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXd sym = Eigen::MatrixXd::Identity(2, 2);
                (void)gcta_linalg::symmetric_eigen(invalid_backend, sym);
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXd win = Eigen::MatrixXd::Identity(2, 2);
                std::vector<uint32_t> bands = {2, 1};
                gcta_linalg::compute_ld_window(
                    invalid_backend, gcta_linalg::ConstMatrixView<double>(win),
                    gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0), 1.0, bands,
                    [](int, int, int, int, const float*, const float*) {});
            })) {
            std::cerr << "unknown BackendKind was not rejected\n";
            return 2;
        }
    }

    // compute_ld_window argument validation and CPU execution.
    {
        gcta_linalg::ExecutionContext bad_threads;
        bad_threads.num_threads = -1;
        Eigen::MatrixXd win = Eigen::MatrixXd::Identity(3, 2);
        Eigen::MatrixXd bad_next = Eigen::MatrixXd::Identity(2, 2);
        std::vector<uint32_t> bands = {2, 1};
        std::vector<uint32_t> bad_bands = {2};
        auto noop = [](int, int, int, int, const float*, const float*) {};
        if (!throws<std::invalid_argument>([&] {
                gcta_linalg::compute_ld_window(bad_threads, gcta_linalg::ConstMatrixView<double>(win),
                                               gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0), 1.0, bands,
                                               noop);
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::compute_ld_window(gcta_linalg::ExecutionContext{},
                                               gcta_linalg::ConstMatrixView<double>(win),
                                               gcta_linalg::ConstMatrixView<double>(bad_next), 1.0, bands, noop);
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::compute_ld_window(gcta_linalg::ExecutionContext{},
                                               gcta_linalg::ConstMatrixView<double>(win),
                                               gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0), 1.0, bad_bands,
                                               noop);
            })) {
            std::cerr << "compute_ld_window did not validate arguments\n";
            return 14;
        }
        int strip_calls = 0;
        gcta_linalg::compute_ld_window(gcta_linalg::ExecutionContext{},
                                       gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0),
                                       gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0), 1.0, {},
                                       [&](int, int, int, int, const float*, const float*) { ++strip_calls; });
        if (strip_calls != 0) {
            std::cerr << "compute_ld_window invoked callback on empty window\n";
            return 15;
        }
    }

    // Dense solvers validate thread count, square shape, and run on CPU.
    {
        gcta_linalg::ExecutionContext bad_threads;
        bad_threads.num_threads = -1;
        Eigen::MatrixXd rect(2, 3);
        rect.setZero();
        Eigen::MatrixXd spd = Eigen::MatrixXd::Identity(3, 3) * 2.0;
        double logdet = 0.0;
        if (!throws<std::invalid_argument>([&] { (void)gcta_linalg::cholesky_inverse(bad_threads, spd, logdet); }) ||
            !throws<std::invalid_argument>([&] { (void)gcta_linalg::cholesky_inverse(gcta_linalg::ExecutionContext{}, rect, logdet); }) ||
            !throws<std::invalid_argument>([&] { (void)gcta_linalg::symmetric_eigen(bad_threads, spd); }) ||
            !throws<std::invalid_argument>([&] { (void)gcta_linalg::symmetric_eigen(gcta_linalg::ExecutionContext{}, rect); })) {
            std::cerr << "dense solvers did not validate arguments\n";
            return 8;
        }
        Eigen::MatrixXd empty(0, 0);
        if (!gcta_linalg::cholesky_inverse(gcta_linalg::ExecutionContext{}, empty, logdet) || logdet != 0.0) {
            std::cerr << "CPU cholesky_inverse failed on empty matrix\n";
            return 9;
        }
        if (!gcta_linalg::cholesky_inverse(gcta_linalg::ExecutionContext{}, spd, logdet) ||
            std::abs(spd(0, 0) - 0.5) > 1e-12 || std::abs(logdet - 3.0 * std::log(2.0)) > 1e-12) {
            std::cerr << "CPU cholesky_inverse mismatch on 2*I\n";
            return 10;
        }
        const auto empty_eig = gcta_linalg::symmetric_eigen(gcta_linalg::ExecutionContext{}, empty);
        if (empty_eig.eigenvalues_.size() != 0 || empty_eig.eigenvectors_.size() != 0) {
            std::cerr << "CPU symmetric_eigen failed on empty matrix\n";
            return 11;
        }
        Eigen::MatrixXd diag = Eigen::Vector3d(1.0, 3.0, 2.0).asDiagonal();
        const auto eig = gcta_linalg::symmetric_eigen(gcta_linalg::ExecutionContext{}, diag);
        if (eig.eigenvalues_.size() != 3 || std::abs(eig.eigenvalues_(0) - 1.0) > 1e-12 ||
            std::abs(eig.eigenvalues_(1) - 2.0) > 1e-12 || std::abs(eig.eigenvalues_(2) - 3.0) > 1e-12) {
            std::cerr << "CPU symmetric_eigen mismatch on diagonal matrix\n";
            return 12;
        }
    }

    // PartitionedGrmAccumulator rejects negative bounds and mismatched host shapes.
    {
        gcta_linalg::ExecutionContext bad_threads;
        bad_threads.num_threads = -1;
        if (!throws<std::invalid_argument>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(bad_threads, 0, 2, out_d.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(gcta_linalg::ExecutionContext{}, -1, 2,
                                                                    out_d.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(gcta_linalg::ExecutionContext{}, 1, 2,
                                                                    out_d.view());
            })) {
            std::cerr << "make_partitioned_grm_accumulator did not validate arguments\n";
            return 4;
        }
    }

    // CPU PartitionedGrmAccumulator matches dense XX^T across multiple marker blocks
    // for both first partition (part_first == 0) and trailing partition (part_first > 0).
    {
        const Eigen::Index total = 9;
        const Eigen::MatrixXd markers = Eigen::MatrixXd::Random(total, 15);
        const Eigen::MatrixXd expected = markers * markers.transpose();

        // First partition: rows [0, 5)
        {
            gcta_linalg::Buffer<double> grm(5, 5);
            grm.view().map().setZero();
            auto acc = gcta_linalg::make_partitioned_grm_accumulator(gcta_linalg::ExecutionContext{}, 0, 5, grm.view());
            const Eigen::MatrixXd block1 = markers.topLeftCorner(5, 7);
            const Eigen::MatrixXd block2 = markers.topRightCorner(5, 8);
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(block1));
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(block2));
            acc->finish(grm.view());
            // Mismatched marker row count fails loudly; empty marker block is a no-op.
            const Eigen::MatrixXd wrong_rows = Eigen::MatrixXd::Zero(3, 2);
            const Eigen::MatrixXd empty_cols(5, 0);
            if (!throws<std::invalid_argument>([&] {
                    acc->accumulate(gcta_linalg::ConstMatrixView<double>(wrong_rows));
                })) {
                std::cerr << "CPU PartitionedGrmAccumulator accepted wrong marker row count\n";
                return 7;
            }
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(empty_cols));
            for (Eigen::Index col = 0; col < 5; ++col) {
                for (Eigen::Index row = col; row < 5; ++row) {
                    if (std::abs(grm.view()(row, col) - expected(row, col)) > 1e-11) {
                        std::cerr << "CPU PartitionedGrmAccumulator first partition mismatch\n";
                        return 5;
                    }
                }
            }
        }
        // Second partition: rows [5, 9), part_first = 5, part_rows = 4
        {
            gcta_linalg::Buffer<double> grm(4, total);
            grm.view().map().setZero();
            auto acc = gcta_linalg::make_partitioned_grm_accumulator(gcta_linalg::ExecutionContext{}, 5, 4, grm.view());
            const Eigen::MatrixXd block1 = markers.leftCols(6);
            const Eigen::MatrixXd block2 = markers.rightCols(9);
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(block1));
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(block2));
            acc->finish(grm.view());
            for (Eigen::Index row = 0; row < 4; ++row) {
                for (Eigen::Index col = 0; col <= 5 + row; ++col) {
                    if (std::abs(grm.view()(row, col) - expected(5 + row, col)) > 1e-11) {
                        std::cerr << "CPU PartitionedGrmAccumulator trailing partition mismatch\n";
                        return 6;
                    }
                }
            }
        }
    }

    if (!check_cpu_ld_index_overflow()) return 20;
    if (!check_cpu_cholesky_index_overflow()) return 21;
    if (!check_partition_sum_overflow()) return 22;
    if (!check_grm_block_size_policy()) return 23;
    if (!check_gram_product_cpu_and_errors()) return 24;

    std::cout << "linalg_dispatch_test: all checks passed\n";
    return 0;
}
