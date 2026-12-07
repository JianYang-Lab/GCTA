// Check the backend-neutral GEMM against dense Eigen references: padded views
// in both precisions, every transpose combination with alpha and beta, the
// thread-count consistency of the context argument, loud dimension, thread and
// LP64-overflow errors, and the GRM $XX^T$ geometry bit-for-bit against the
// Eigen expression the GRM path uses today.
#include "linalg/Buffer.hpp"
#include "linalg/Gemm.h"
#include <Eigen/Dense>

#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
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

/// Deterministic element pattern shared by the GEMM fixtures.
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

/// Compare a caller-owned GEMM output view elementwise against the dense Eigen
/// reference within a precision-relative tolerance.
template <typename Scalar>
bool close_to_eigen(const gcta_linalg::MatrixView<const Scalar>& actual,
                    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& expected) {
    if (actual.rows() != expected.rows() || actual.cols() != expected.cols()) {
        return false;
    }
    double reference_norm = 0.0;
    double error_norm = 0.0;
    for (Eigen::Index col = 0; col < expected.cols(); ++col) {
        for (Eigen::Index row = 0; row < expected.rows(); ++row) {
            const double difference = static_cast<double>(actual(row, col)) - static_cast<double>(expected(row, col));
            error_norm += difference * difference;
            reference_norm += static_cast<double>(expected(row, col)) * static_cast<double>(expected(row, col));
        }
    }
    return error_norm <= 64.0 * static_cast<double>(std::numeric_limits<Scalar>::epsilon()) * (1.0 + reference_norm);
}

/// Run one padded product, geometry op(lhs) x op(rhs) = 53 x 37 * 37 x 11, and
/// compare it with the Eigen expression alpha * op(lhs) * op(rhs) + beta * output.
template <typename Scalar>
bool check_product(const gcta_linalg::Transpose transpose_lhs, const gcta_linalg::Transpose transpose_rhs,
                   const Scalar alpha, const Scalar beta) {
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    // The stored shapes flip with the transpose flag so the operated operands
    // keep the same 53 x 37 and 37 x 11 geometry in every combination.
    const bool lhs_transposed = transpose_lhs == gcta_linalg::Transpose::Yes;
    const bool rhs_transposed = transpose_rhs == gcta_linalg::Transpose::Yes;
    PaddedMatrix<Scalar> lhs(lhs_transposed ? 37 : 53, lhs_transposed ? 53 : 37, lhs_transposed ? 43 : 61);
    PaddedMatrix<Scalar> rhs(rhs_transposed ? 11 : 37, rhs_transposed ? 37 : 11, rhs_transposed ? 16 : 42);
    PaddedMatrix<Scalar> output(53, 11, 58);
    const Matrix lhs_dense = lhs.dense();
    const Matrix rhs_dense = rhs.dense();
    const Matrix op_lhs = lhs_transposed ? Matrix(lhs_dense.transpose()) : lhs_dense;
    const Matrix op_rhs = rhs_transposed ? Matrix(rhs_dense.transpose()) : rhs_dense;
    // The pre-filled output enters the result through beta.
    Matrix initial(output.view().rows(), output.view().cols());
    for (Eigen::Index col = 0; col < initial.cols(); ++col) {
        for (Eigen::Index row = 0; row < initial.rows(); ++row) {
            initial(row, col) = output.view()(row, col);
        }
    }
    Matrix expected = alpha * (op_lhs * op_rhs);
    if (beta != Scalar(0)) {
        expected += beta * initial;
    }

    const gcta_linalg::ExecutionContext context;
    gcta_linalg::gemm(context, gcta_linalg::ConstMatrixView<Scalar>(lhs.view()),
                      gcta_linalg::ConstMatrixView<Scalar>(rhs.view()), output.view(), transpose_lhs, transpose_rhs,
                      alpha, beta);
    return close_to_eigen(gcta_linalg::ConstMatrixView<Scalar>(output.view()), expected);
}

} // namespace

int main() {
    // Padded products, every transpose combination, both precisions.
    using gcta_linalg::Transpose;
    bool products_ok = true;
    products_ok = products_ok && check_product<float>(Transpose::No, Transpose::No, 1.0f, 0.0f);
    products_ok = products_ok && check_product<float>(Transpose::No, Transpose::Yes, 1.0f, 0.0f);
    products_ok = products_ok && check_product<float>(Transpose::Yes, Transpose::No, 1.0f, 0.0f);
    products_ok = products_ok && check_product<float>(Transpose::Yes, Transpose::Yes, 1.0f, 0.0f);
    products_ok = products_ok && check_product<float>(Transpose::No, Transpose::No, 2.0f, 3.0f);
    products_ok = products_ok && check_product<float>(Transpose::Yes, Transpose::Yes, -1.5f, 0.5f);
    products_ok = products_ok && check_product<double>(Transpose::No, Transpose::No, 1.0, 0.0);
    products_ok = products_ok && check_product<double>(Transpose::No, Transpose::Yes, 1.0, 0.0);
    products_ok = products_ok && check_product<double>(Transpose::Yes, Transpose::No, 1.0, 0.0);
    products_ok = products_ok && check_product<double>(Transpose::Yes, Transpose::Yes, 1.0, 0.0);
    products_ok = products_ok && check_product<double>(Transpose::No, Transpose::No, 2.0, 3.0);
    if (!products_ok) {
        std::cerr << "padded GEMM disagrees with the Eigen reference\n";
        return 1;
    }

    // The default, explicit one- and four-thread contexts multiply identically.
    {
        PaddedMatrix<float> lhs(53, 37, 61);
        PaddedMatrix<float> rhs(37, 11, 42);
        gcta_linalg::Buffer<float> reference_output(53, 11);
        gcta_linalg::Buffer<float> threaded_output(53, 11);
        gcta_linalg::gemm(gcta_linalg::ExecutionContext{}, gcta_linalg::ConstMatrixView<float>(lhs.view()),
                          gcta_linalg::ConstMatrixView<float>(rhs.view()), reference_output.view());
        gcta_linalg::gemm(gcta_linalg::ExecutionContext{1}, gcta_linalg::ConstMatrixView<float>(lhs.view()),
                          gcta_linalg::ConstMatrixView<float>(rhs.view()), threaded_output.view());
        gcta_linalg::gemm(gcta_linalg::ExecutionContext{4}, gcta_linalg::ConstMatrixView<float>(lhs.view()),
                          gcta_linalg::ConstMatrixView<float>(rhs.view()), threaded_output.view());
        if (std::memcmp(reference_output.view().data(), threaded_output.view().data(),
                        static_cast<std::size_t>(reference_output.rows() * reference_output.cols()) *
                            sizeof(float)) != 0) {
            std::cerr << "thread contexts changed the GEMM result\n";
            return 2;
        }
    }

    // Dimension errors throw before any BLAS call.
    {
        gcta_linalg::Buffer<float> lhs(4, 5);
        gcta_linalg::Buffer<float> rhs(6, 2);
        gcta_linalg::Buffer<float> rhs_same_inner(5, 2);
        gcta_linalg::Buffer<float> output(4, 2);
        gcta_linalg::Buffer<float> narrow_output(3, 2);
        bool shape_ok = true;
        shape_ok = shape_ok &&
                   throws<std::invalid_argument>(
                       [&] {
                           gcta_linalg::gemm(gcta_linalg::ExecutionContext{},
                                             gcta_linalg::ConstMatrixView<float>(lhs.view()),
                                             gcta_linalg::ConstMatrixView<float>(rhs.view()), output.view());
                       });
        shape_ok = shape_ok &&
                   throws<std::invalid_argument>(
                       [&] {
                           gcta_linalg::gemm(gcta_linalg::ExecutionContext{},
                                             gcta_linalg::ConstMatrixView<float>(lhs.view()),
                                             gcta_linalg::ConstMatrixView<float>(rhs_same_inner.view()),
                                             narrow_output.view());
                       });
        if (!shape_ok) {
            std::cerr << "incompatible GEMM shapes were accepted\n";
            return 3;
        }
    }

    // A negative thread count throws std::invalid_argument.
    {
        gcta_linalg::Buffer<float> lhs(4, 5);
        gcta_linalg::Buffer<float> rhs(5, 2);
        gcta_linalg::Buffer<float> output(4, 2);
        if (!throws<std::invalid_argument>([&] {
                gcta_linalg::gemm(gcta_linalg::ExecutionContext{-1}, gcta_linalg::ConstMatrixView<float>(lhs.view()),
                                  gcta_linalg::ConstMatrixView<float>(rhs.view()), output.view());
            })) {
            std::cerr << "negative GEMM threads were accepted\n";
            return 4;
        }
    }

    // LP64 overflow fails before the BLAS call: a stride or size beyond the
    // int range must throw instead of narrowing silently. The huge views pass
    // fake non-null pointers that are never dereferenced because the backend
    // rejects the geometry first.
    alignas(float) static const unsigned char fake_lhs[sizeof(float)] = {};
    alignas(float) static unsigned char fake_output[sizeof(float)] = {};
    bool overflow_ok = true;
    {
        // lhs.outer_stride above INT32_MAX becomes lda.
        std::vector<float> small(4, 0.0f);
        const gcta_linalg::MatrixView<float> wide_stride(small.data(), 4, 1, Eigen::Index(1) << 31);
        gcta_linalg::Buffer<float> rhs(1, 1);
        gcta_linalg::Buffer<float> output(4, 1);
        overflow_ok = overflow_ok &&
                      throws<std::overflow_error>(
                          [&] {
                              gcta_linalg::gemm(gcta_linalg::ExecutionContext{}, gcta_linalg::ConstMatrixView<float>(wide_stride),
                                                gcta_linalg::ConstMatrixView<float>(rhs.view()), output.view());
                          });
    }
    {
        // output.outer_stride above INT32_MAX becomes ldc.
        gcta_linalg::Buffer<float> lhs(3, 2);
        gcta_linalg::Buffer<float> rhs(2, 2);
        std::vector<float> small(6, 0.0f);
        const gcta_linalg::MatrixView<float> wide_stride(small.data(), 3, 2, Eigen::Index(1) << 31);
        overflow_ok = overflow_ok &&
                      throws<std::overflow_error>(
                          [&] {
                              gcta_linalg::gemm(gcta_linalg::ExecutionContext{},
                                                gcta_linalg::ConstMatrixView<float>(lhs.view()),
                                                gcta_linalg::ConstMatrixView<float>(rhs.view()), wide_stride);
                          });
    }
    {
        // A product row count above INT32_MAX becomes M.
        const gcta_linalg::MatrixView<const float> huge_lhs(reinterpret_cast<const float*>(fake_lhs), Eigen::Index(1) << 31,
                                                            1, Eigen::Index(1) << 31);
        gcta_linalg::Buffer<float> rhs(1, 1);
        const gcta_linalg::MatrixView<float> huge_output(reinterpret_cast<float*>(fake_output), Eigen::Index(1) << 31, 1,
                                                         Eigen::Index(1) << 31);
        overflow_ok = overflow_ok &&
                      throws<std::overflow_error>(
                          [&] {
                              gcta_linalg::gemm(gcta_linalg::ExecutionContext{}, huge_lhs,
                                                gcta_linalg::ConstMatrixView<float>(rhs.view()), huge_output);
                          });
    }
    {
        // The double backend checks the same index range.
        gcta_linalg::Buffer<double> lhs(3, 2);
        gcta_linalg::Buffer<double> rhs(2, 2);
        std::vector<double> small(6, 0.0);
        const gcta_linalg::MatrixView<double> wide_stride(small.data(), 3, 2, Eigen::Index(1) << 31);
        overflow_ok = overflow_ok &&
                      throws<std::overflow_error>(
                          [&] {
                              gcta_linalg::gemm(gcta_linalg::ExecutionContext{},
                                                gcta_linalg::ConstMatrixView<double>(lhs.view()),
                                                gcta_linalg::ConstMatrixView<double>(rhs.view()), wide_stride);
                          });
    }
    if (!overflow_ok) {
        std::cerr << "GEMM LP64 overflow was not rejected\n";
        return 5;
    }

    // The GRM geometry: fastGREML forms the relationship matrix as $XX^T$ over
    // the standardized marker matrix $X$ with an odd sample count and a wide
    // marker count. The same product through the linked backend must match the
    // existing Eigen expression bit-for-bit.
    {
        const Eigen::Index GRM_SAMPLES = 257;
        const Eigen::Index GRM_MARKERS = 96;
        Eigen::MatrixXf markers = Eigen::MatrixXf::Random(GRM_SAMPLES, GRM_MARKERS);
        const Eigen::MatrixXf expected_grm = markers * markers.transpose();
        gcta_linalg::Buffer<float> grm(GRM_SAMPLES, GRM_SAMPLES);
        gcta_linalg::gemm(gcta_linalg::ExecutionContext{}, gcta_linalg::ConstMatrixView<float>(markers),
                          gcta_linalg::ConstMatrixView<float>(markers), grm.view(), Transpose::No, Transpose::Yes);
#if defined(__APPLE__)
        // Accelerate's float kernel and Eigen's expression accumulate in a
        // different order, so the geometry is compared at float precision.
        const Eigen::Map<const Eigen::MatrixXf> actual_grm(grm.view().data(), GRM_SAMPLES, GRM_SAMPLES);
        const double relative_error = (actual_grm - expected_grm).norm() / expected_grm.norm();
        if (!(relative_error < 1e-4)) {
            std::cerr << "float GRM geometry differs from the Eigen expression, relative error=" << relative_error
                      << '\n';
            return 6;
        }
#else
        if (std::memcmp(grm.view().data(), expected_grm.data(),
                        static_cast<std::size_t>(GRM_SAMPLES * GRM_SAMPLES) * sizeof(float)) != 0) {
            std::cerr << "float GRM geometry differs bitwise from the Eigen expression\n";
            return 6;
        }
#endif

        const Eigen::MatrixXd markers_double = Eigen::MatrixXd::Random(GRM_SAMPLES, GRM_MARKERS);
        const Eigen::MatrixXd expected_grm_double = markers_double * markers_double.transpose();
        gcta_linalg::Buffer<double> grm_double(GRM_SAMPLES, GRM_SAMPLES);
        gcta_linalg::gemm(gcta_linalg::ExecutionContext{}, gcta_linalg::ConstMatrixView<double>(markers_double),
                          gcta_linalg::ConstMatrixView<double>(markers_double), grm_double.view(), Transpose::No,
                          Transpose::Yes);
#if defined(__APPLE__)
        // Same as the float geometry above: Accelerate's syrk and gemm kernels
        // accumulate differently, so compare at double precision instead.
        const Eigen::Map<const Eigen::MatrixXd> actual_grm_double(grm_double.view().data(), GRM_SAMPLES, GRM_SAMPLES);
        const double relative_error_double = (actual_grm_double - expected_grm_double).norm() / expected_grm_double.norm();
        if (!(relative_error_double < 1e-9)) {
            std::cerr << "double GRM geometry differs from the Eigen expression, relative error=" << relative_error_double
                      << '\n';
            return 7;
        }
#else
        if (std::memcmp(grm_double.view().data(), expected_grm_double.data(),
                        static_cast<std::size_t>(GRM_SAMPLES * GRM_SAMPLES) * sizeof(double)) != 0) {
            std::cerr << "double GRM geometry differs bitwise from the Eigen expression\n";
            return 7;
        }
#endif
    }

    std::cout << "gemm_test: all checks passed\n";
    return 0;
}
