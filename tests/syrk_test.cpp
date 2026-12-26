// Check the backend-neutral lower-triangular SYRK against dense Eigen
// references and the already validated GEMM: padded views in both precisions,
// alpha and beta with lower-only scaling, the untouched upper-triangle
// sentinel, loud shape, thread and LP64-overflow errors, the thread-count
// consistency of the context argument, and the GRM $XX^T$ geometry within the
// GEMM test's tolerance per column tail, so unwritten upper storage never
// enters a comparison. MKL's symmetric kernels accumulate differently from
// gemm, so cross-kernel comparisons are tolerance-based; the bitwise checks
// are same-kernel only: thread-context self-consistency and the sentinel.
#include "linalg/Buffer.hpp"
#include "linalg/Gemm.h"
#include "linalg/Syrk.h"
#include "../src/linalg/BackendHooks.h"
#include <Eigen/Dense>

#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

/// True when the callable throws exactly the given exception type.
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

/// Deterministic element pattern shared by the SYRK fixtures.
template <typename Scalar>
Scalar pattern_value(Eigen::Index row, Eigen::Index col) {
    return static_cast<Scalar>(static_cast<double>((row * 31 + col * 17) % 101) / 101.0 - 0.5);
}

/// Column-major storage whose outer stride exceeds the row count, filled with
/// the shared pattern so a stride bug cannot hide behind zero padding.
template <typename Scalar>
class PaddedMatrix {
  public:
    PaddedMatrix(Eigen::Index rows, Eigen::Index cols, Eigen::Index outer_stride)
        : elements_(static_cast<std::size_t>((cols - 1) * outer_stride + rows)),
          view_(elements_.data(), rows, cols, outer_stride) {
        for (Eigen::Index col = 0; col < cols; ++col) {
            for (Eigen::Index row = 0; row < rows; ++row) {
                view_(row, col) = pattern_value<Scalar>(row, col);
            }
        }
    }

    gcta_linalg::MatrixView<Scalar> view() {
        return view_;
    }

    gcta_linalg::MatrixView<const Scalar> view() const {
        return view_;
    }

    /// Eigen copy of the same values, the reference operand.
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dense() const {
        Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> matrix(view_.rows(), view_.cols());
        for (Eigen::Index col = 0; col < view_.cols(); ++col) {
            for (Eigen::Index row = 0; row < view_.rows(); ++row) {
                matrix(row, col) = view_(row, col);
            }
        }
        return matrix;
    }

  private:
    std::vector<Scalar> elements_;
    gcta_linalg::MatrixView<Scalar> view_;
};

/// Caller-owned padded output that starts at the sentinel value: after SYRK
/// the upper triangle must still hold these exact bits.
template <typename Scalar>
class SentinelOutput {
  public:
    SentinelOutput(Eigen::Index rows, Eigen::Index cols, Eigen::Index outer_stride, Scalar sentinel)
        : sentinel_(sentinel), elements_(static_cast<std::size_t>((cols - 1) * outer_stride + rows), sentinel),
          view_(elements_.data(), rows, cols, outer_stride) {
    }

    gcta_linalg::MatrixView<Scalar> view() {
        return view_;
    }

    /// Write one element, e.g. a patterned lower triangle for beta.
    void store(Eigen::Index row, Eigen::Index col, Scalar value) {
        view_(row, col) = value;
    }

    /// True when every strictly-upper element still holds the sentinel value.
    bool all_sentinel_above_diagonal() const {
        for (Eigen::Index col = 1; col < view_.cols(); ++col) {
            for (Eigen::Index row = 0; row < col; ++row) {
                if (!(view_(row, col) == sentinel_)) {
                    return false;
                }
            }
        }
        return true;
    }

    /// Eigen copy of the stored values, the beta operand of the reference.
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dense() const {
        Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> matrix(view_.rows(), view_.cols());
        for (Eigen::Index col = 0; col < view_.cols(); ++col) {
            for (Eigen::Index row = 0; row < view_.rows(); ++row) {
                matrix(row, col) = view_(row, col);
            }
        }
        return matrix;
    }

  private:
    Scalar sentinel_;
    std::vector<Scalar> elements_;
    gcta_linalg::MatrixView<Scalar> view_;
};

/// Compare the lower triangle of a SYRK output view elementwise against the
/// dense Eigen reference within a precision-relative tolerance. The upper
/// triangle stays out of the norms: SYRK never writes it.
template <typename Scalar>
bool lower_close_to_eigen(const gcta_linalg::MatrixView<const Scalar>& actual,
                          const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& expected) {
    if (actual.rows() != expected.rows() || actual.cols() != expected.cols()) {
        return false;
    }
    double reference_norm = 0.0;
    double error_norm = 0.0;
    for (Eigen::Index col = 0; col < expected.cols(); ++col) {
        for (Eigen::Index row = col; row < expected.rows(); ++row) {
            const double difference = static_cast<double>(actual(row, col)) - static_cast<double>(expected(row, col));
            error_norm += difference * difference;
            reference_norm += static_cast<double>(expected(row, col)) * static_cast<double>(expected(row, col));
        }
    }
    return error_norm <= 64.0 * static_cast<double>(std::numeric_limits<Scalar>::epsilon()) * (1.0 + reference_norm);
}

/// Compare the lower triangle of two SYRK-shaped views within a
/// precision-relative tolerance, mirroring the GEMM test's Eigen bound. MKL's
/// symmetric kernels accumulate differently from gemm, so the cross-check
/// against the validated GEMM path is a tolerance equality, not bitwise; the
/// bitwise checks are reserved for thread-context self-consistency.
template <typename Scalar>
bool lower_close_to_view(const gcta_linalg::MatrixView<const Scalar>& actual,
                         const gcta_linalg::MatrixView<const Scalar>& expected) {
    if (actual.rows() != expected.rows() || actual.cols() != expected.cols()) {
        return false;
    }
    double reference_norm = 0.0;
    double error_norm = 0.0;
    for (Eigen::Index col = 0; col < expected.cols(); ++col) {
        for (Eigen::Index row = col; row < expected.rows(); ++row) {
            const double difference = static_cast<double>(actual(row, col)) - static_cast<double>(expected(row, col));
            error_norm += difference * difference;
            reference_norm += static_cast<double>(expected(row, col)) * static_cast<double>(expected(row, col));
        }
    }
    return error_norm <= 64.0 * static_cast<double>(std::numeric_limits<Scalar>::epsilon()) * (1.0 + reference_norm);
}

/// Bitwise per-column lower-tail comparison: column j contributes the stored
/// rows j..N-1 only, so an uninitialized or unwritten upper triangle never
/// enters the memcmp.
template <typename Scalar>
bool lower_tails_equal(const gcta_linalg::MatrixView<const Scalar>& actual,
                       const gcta_linalg::MatrixView<const Scalar>& expected) {
    if (actual.rows() != expected.rows() || actual.cols() != expected.cols()) {
        return false;
    }
    for (Eigen::Index col = 0; col < expected.cols(); ++col) {
        const std::size_t tail = static_cast<std::size_t>(expected.rows() - col);
        if (std::memcmp(actual.data() + col * actual.outer_stride() + col,
                        expected.data() + col * expected.outer_stride() + col, tail * sizeof(Scalar)) != 0) {
            return false;
        }
    }
    return true;
}

/// Run one padded rank-k update of shape input N x K -> output N x N and
/// compare its lower triangle with alpha * input * input^T + beta * lower
/// output; the upper triangle must still hold the sentinel bits.
template <typename Scalar>
bool check_update(const Eigen::Index rows, const Eigen::Index inner, const Eigen::Index input_stride,
                  const Eigen::Index output_stride, const Scalar alpha, const Scalar beta) {
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    PaddedMatrix<Scalar> input(rows, inner, input_stride);
    SentinelOutput<Scalar> output(rows, rows, output_stride, Scalar(-1.0e30));
    // A nonzero beta must scale the pre-existing lower triangle only, so the
    // lower starts at the shared pattern and the upper stays at the sentinel.
    const Matrix initial = [&] {
        if (beta != Scalar(0)) {
            for (Eigen::Index col = 0; col < rows; ++col) {
                for (Eigen::Index row = col; row < rows; ++row) {
                    output.store(row, col, pattern_value<Scalar>(row, col));
                }
            }
        }
        return output.dense();
    }();
    Matrix expected = alpha * (input.dense() * input.dense().transpose());
    if (beta != Scalar(0)) {
        for (Eigen::Index col = 0; col < rows; ++col) {
            for (Eigen::Index row = col; row < rows; ++row) {
                expected(row, col) += beta * initial(row, col);
            }
        }
    }

    const gcta_linalg::ExecutionContext context;
    gcta_linalg::syrk_lower(context, gcta_linalg::ConstMatrixView<Scalar>(input.view()), output.view(), alpha, beta);
    if (!output.all_sentinel_above_diagonal()) {
        std::cerr << "syrk wrote the sentinel upper triangle\n";
        return false;
    }
    return lower_close_to_eigen(gcta_linalg::ConstMatrixView<Scalar>(output.view()), expected);
}

} // namespace

int main() {
    // Padded rank-k updates, both precisions, alpha/beta including lower-only
    // beta scaling; every case also proves the upper sentinel survived.
    bool updates_ok = true;
    updates_ok = updates_ok && check_update<float>(53, 37, 61, 58, 1.0f, 0.0f);
    updates_ok = updates_ok && check_update<float>(53, 37, 61, 58, 2.0f, 3.0f);
    updates_ok = updates_ok && check_update<float>(53, 37, 61, 58, -1.5f, 0.5f);
    updates_ok = updates_ok && check_update<float>(64, 48, 71, 70, 1.0f, 0.0f);
    updates_ok = updates_ok && check_update<float>(64, 48, 71, 70, 0.5f, -2.0f);
    updates_ok = updates_ok && check_update<float>(128, 128, 133, 130, 1.0f, 0.0f);
    updates_ok = updates_ok && check_update<float>(129, 7, 130, 129, 1.0f, 4.0f);
    updates_ok = updates_ok && check_update<double>(53, 37, 61, 58, 1.0, 0.0);
    updates_ok = updates_ok && check_update<double>(53, 37, 61, 58, 2.0, 3.0);
    updates_ok = updates_ok && check_update<double>(64, 48, 71, 70, 1.0, 0.0);
    updates_ok = updates_ok && check_update<double>(128, 96, 130, 129, -2.0, 1.5);
    if (!updates_ok) {
        std::cerr << "padded SYRK disagrees with the Eigen reference\n";
        return 1;
    }

    // The GRM geometry: the relationship matrix is $XX^T$ over the standardized
    // marker matrix X. The lower triangle through the linked SYRK must match
    // the existing Eigen expression and the already validated GEMM within the
    // GEMM test's tolerance, per column tail, across odd, even and 128-panel
    // shapes; the bitwise invariant is the thread-context self-consistency
    // checked below.
    {
        const gcta_linalg::ExecutionContext context;
        const std::vector<std::pair<Eigen::Index, Eigen::Index>> shapes{{257, 96}, {128, 128}, {129, 65}, {64, 63}};
        bool geometry_ok = true;
        for (const auto& [samples, markers] : shapes) {
            PaddedMatrix<float> input(samples, markers, samples + 5);
            const Eigen::MatrixXf dense_input = input.dense();
            const Eigen::MatrixXf expected_eigen = dense_input * dense_input.transpose();
            gcta_linalg::Buffer<float> grm(samples, samples);
            gcta_linalg::syrk_lower(context, gcta_linalg::ConstMatrixView<float>(input.view()), grm.view());
            const gcta_linalg::MatrixView<const float> expected_view(expected_eigen);
            if (!lower_close_to_view<float>(grm.const_view(), expected_view)) {
                std::cerr << "float SYRK disagrees with the Eigen expression at " << samples << "x" << markers << "\n";
                geometry_ok = false;
            }
            gcta_linalg::Buffer<float> grm_gemm(samples, samples);
            gcta_linalg::gemm(context, gcta_linalg::ConstMatrixView<float>(input.view()),
                              gcta_linalg::ConstMatrixView<float>(input.view()), grm_gemm.view(),
                              gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes);
            if (!lower_close_to_view<float>(grm.const_view(), grm_gemm.const_view())) {
                std::cerr << "float SYRK disagrees with the GEMM backend at " << samples << "x" << markers << "\n";
                geometry_ok = false;
            }

            PaddedMatrix<double> input_double(samples, markers, samples + 7);
            const Eigen::MatrixXd dense_input_double = input_double.dense();
            const Eigen::MatrixXd expected_eigen_double = dense_input_double * dense_input_double.transpose();
            gcta_linalg::Buffer<double> grm_double(samples, samples);
            gcta_linalg::syrk_lower(context, gcta_linalg::ConstMatrixView<double>(input_double.view()),
                                    grm_double.view());
            const gcta_linalg::MatrixView<const double> expected_view_double(expected_eigen_double);
            if (!lower_close_to_view<double>(grm_double.const_view(), expected_view_double)) {
                std::cerr << "double SYRK disagrees with the Eigen expression at " << samples << "x" << markers
                          << "\n";
                geometry_ok = false;
            }
            gcta_linalg::Buffer<double> grm_gemm_double(samples, samples);
            gcta_linalg::gemm(context, gcta_linalg::ConstMatrixView<double>(input_double.view()),
                              gcta_linalg::ConstMatrixView<double>(input_double.view()), grm_gemm_double.view(),
                              gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes);
            if (!lower_close_to_view<double>(grm_double.const_view(), grm_gemm_double.const_view())) {
                std::cerr << "double SYRK disagrees with the GEMM backend at " << samples << "x" << markers << "\n";
                geometry_ok = false;
            }
        }
        if (!geometry_ok) {
            return 2;
        }
    }

    // The default, explicit one- and four-thread contexts multiply the lower
    // triangle identically, bitwise.
    {
        PaddedMatrix<float> input(128, 96, 133);
        gcta_linalg::Buffer<float> reference_output(128, 128);
        gcta_linalg::Buffer<float> one_thread_output(128, 128);
        gcta_linalg::Buffer<float> four_thread_output(128, 128);
        gcta_linalg::syrk_lower(gcta_linalg::ExecutionContext{}, gcta_linalg::ConstMatrixView<float>(input.view()),
                                reference_output.view());
        gcta_linalg::syrk_lower(gcta_linalg::ExecutionContext{1}, gcta_linalg::ConstMatrixView<float>(input.view()),
                                one_thread_output.view());
        gcta_linalg::syrk_lower(gcta_linalg::ExecutionContext{4}, gcta_linalg::ConstMatrixView<float>(input.view()),
                                four_thread_output.view());
        if (!lower_tails_equal<float>(reference_output.const_view(), one_thread_output.const_view()) ||
            !lower_tails_equal<float>(reference_output.const_view(), four_thread_output.const_view())) {
            std::cerr << "thread contexts changed the SYRK result\n";
            return 3;
        }
    }

    // Shape errors throw before any BLAS call: the output must be square with
    // the input's row count.
    {
        gcta_linalg::Buffer<float> input(4, 5);
        gcta_linalg::Buffer<float> short_rows(3, 3);
        gcta_linalg::Buffer<float> wide_cols(4, 5);
        bool shape_ok = true;
        shape_ok = shape_ok &&
                   throws<std::invalid_argument>([&] {
                       gcta_linalg::syrk_lower(gcta_linalg::ExecutionContext{},
                                               gcta_linalg::ConstMatrixView<float>(input.view()), short_rows.view());
                   });
        shape_ok = shape_ok &&
                   throws<std::invalid_argument>([&] {
                       gcta_linalg::syrk_lower(gcta_linalg::ExecutionContext{},
                                               gcta_linalg::ConstMatrixView<float>(input.view()), wide_cols.view());
                   });
        if (!shape_ok) {
            std::cerr << "incompatible SYRK shapes were accepted\n";
            return 4;
        }
    }

    // A negative thread count throws std::invalid_argument. Shared dispatch now
    // rejects the public call first, so also call cpu::syrk_lower directly to
    // keep the CPU backend's internal defensive check exercised.
    {
        gcta_linalg::Buffer<float> input(4, 2);
        gcta_linalg::Buffer<float> output(4, 4);
        gcta_linalg::Buffer<double> input_double(4, 2);
        gcta_linalg::Buffer<double> output_double(4, 4);
        input.view().map().setZero();
        output.view().map().setZero();
        input_double.view().map().setZero();
        output_double.view().map().setZero();
        const gcta_linalg::ExecutionContext bad_threads{-1};
        if (!throws<std::invalid_argument>([&] {
                gcta_linalg::syrk_lower(bad_threads, gcta_linalg::ConstMatrixView<float>(input.view()),
                                        output.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::cpu::syrk_lower(bad_threads, gcta_linalg::ConstMatrixView<float>(input.view()),
                                             output.view(), 1.0f, 0.0f);
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::cpu::syrk_lower(
                    bad_threads, gcta_linalg::ConstMatrixView<double>(input_double.view()), output_double.view(), 1.0,
                    0.0);
            })) {
            std::cerr << "negative SYRK threads were accepted\n";
            return 5;
        }
    }

    // LP64 overflow fails before the BLAS call: a size or stride beyond the
    // int range must throw instead of narrowing silently. The huge views pass
    // fake non-null pointers that are never dereferenced because the backend
    // rejects the geometry first.
    alignas(float) static const unsigned char fake_input[sizeof(float)] = {};
    alignas(float) static unsigned char fake_output[sizeof(float)] = {};
    bool overflow_ok = true;
    {
        // A row count above INT32_MAX becomes N.
        const gcta_linalg::MatrixView<const float> huge_input(reinterpret_cast<const float*>(fake_input),
                                                              Eigen::Index(1) << 31, 1, Eigen::Index(1) << 31);
        const gcta_linalg::MatrixView<float> huge_output(reinterpret_cast<float*>(fake_output), Eigen::Index(1) << 31,
                                                         Eigen::Index(1) << 31, Eigen::Index(1) << 31);
        overflow_ok = overflow_ok &&
                      throws<std::overflow_error>([&] {
                          gcta_linalg::syrk_lower(gcta_linalg::ExecutionContext{}, huge_input, huge_output);
                      });
    }
    {
        // An inner dimension above INT32_MAX becomes K.
        std::vector<float> small(16, 0.0f);
        const gcta_linalg::MatrixView<const float> deep_input(small.data(), 4, Eigen::Index(1) << 31, 4);
        gcta_linalg::Buffer<float> output(4, 4);
        overflow_ok = overflow_ok &&
                      throws<std::overflow_error>([&] {
                          gcta_linalg::syrk_lower(gcta_linalg::ExecutionContext{}, deep_input, output.view());
                      });
    }
    {
        // input.outer_stride above INT32_MAX becomes lda.
        std::vector<float> small(4, 0.0f);
        const gcta_linalg::MatrixView<const float> wide_stride(small.data(), 4, 1, Eigen::Index(1) << 31);
        gcta_linalg::Buffer<float> output(4, 4);
        overflow_ok = overflow_ok &&
                      throws<std::overflow_error>([&] {
                          gcta_linalg::syrk_lower(gcta_linalg::ExecutionContext{}, wide_stride, output.view());
                      });
    }
    {
        // output.outer_stride above INT32_MAX becomes ldc.
        gcta_linalg::Buffer<float> input(4, 2);
        std::vector<float> small(16, 0.0f);
        const gcta_linalg::MatrixView<float> wide_stride(small.data(), 4, 4, Eigen::Index(1) << 31);
        overflow_ok = overflow_ok &&
                      throws<std::overflow_error>([&] {
                          gcta_linalg::syrk_lower(gcta_linalg::ExecutionContext{},
                                                  gcta_linalg::ConstMatrixView<float>(input.view()), wide_stride);
                      });
    }
    {
        // The double backend checks the same index range.
        gcta_linalg::Buffer<double> input(3, 2);
        std::vector<double> small(9, 0.0);
        const gcta_linalg::MatrixView<double> wide_stride(small.data(), 3, 3, Eigen::Index(1) << 31);
        overflow_ok = overflow_ok &&
                      throws<std::overflow_error>([&] {
                          gcta_linalg::syrk_lower(gcta_linalg::ExecutionContext{},
                                                  gcta_linalg::ConstMatrixView<double>(input.view()), wide_stride);
                      });
    }
    if (!overflow_ok) {
        std::cerr << "SYRK LP64 overflow was not rejected\n";
        return 6;
    }

    std::cout << "syrk_test: all checks passed\n";
    return 0;
}
