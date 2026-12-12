#include "infra/numeric_backend.h"

#include "BackendHooks.h"
#include "HostFolded.h"

#include <omp.h>

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace gcta_linalg {
namespace {

// K23 (docs/development/known_issues.md): evaluate the panel products through
// the CPU GEMM backend (Accelerate on macOS), which is bit-stable across
// thread counts. With EIGEN_USE_BLAS the Eigen variant issues the same calls;
// the K23 measurements found bit-identical products. This variant calls the
// backend directly. The views borrow the existing blocks, strides included, and
// the symmetric diagonal blocks go through symm without being materialized.
template <typename Scalar, typename Lhs, typename Rhs>
void panel_gemm(const Lhs& lhs, const Rhs& rhs, MatrixView<Scalar> output, Transpose transpose_lhs,
                Transpose transpose_rhs, Scalar beta) {
    cpu::gemm(ExecutionContext{}, ConstMatrixView<Scalar>(lhs.data(), lhs.rows(), lhs.cols(), lhs.outerStride()),
              ConstMatrixView<Scalar>(rhs.data(), rhs.rows(), rhs.cols(), rhs.outerStride()), output, transpose_lhs,
              transpose_rhs, Scalar(1), beta);
}

// The diagonal blocks are stored as a single triangle, so BLAS consumes them in
// place through symm and no dense symmetric copy is needed. The shapes are
// validated as in the GEMM backend, and the index narrowing stays checked.
template <typename Scalar, typename DiagonalBlock, typename Rhs>
void panel_symm(const DiagonalBlock& diagonal_block, const Rhs& rhs, MatrixView<Scalar> output, CBLAS_UPLO uplo,
                Scalar beta) {
    const Eigen::Index output_rows = output.rows();
    const Eigen::Index output_cols = output.cols();
    // symm multiplies from the left, so the block has to be square with one
    // row per output row, and rhs has to supply a row per output row.
    if (diagonal_block.rows() != diagonal_block.cols() || diagonal_block.rows() != output_rows) {
        throw std::invalid_argument("symm: diagonal block must be square and match the output rows");
    }
    if (rhs.rows() != output_rows) {
        throw std::invalid_argument("symm: rhs rows do not match the output rows");
    }
    if (output_rows > std::numeric_limits<int>::max() || output_cols > std::numeric_limits<int>::max() ||
        diagonal_block.outerStride() > std::numeric_limits<int>::max() ||
        rhs.outerStride() > std::numeric_limits<int>::max() || output.outer_stride() > std::numeric_limits<int>::max()) {
        throw std::overflow_error("symm: dimension exceeds the LP64 BLAS index range");
    }
    const int lda = static_cast<int>(diagonal_block.outerStride());
    const int ldb = static_cast<int>(rhs.outerStride());
    const int ldc = static_cast<int>(output.outer_stride());
    if constexpr (std::is_same<Scalar, float>::value) {
        cblas_ssymm(CblasColMajor, CblasLeft, uplo, static_cast<int>(output_rows), static_cast<int>(output_cols), Scalar(1),
                    diagonal_block.data(), lda, rhs.data(), ldb, beta, output.data(), ldc);
    } else {
        cblas_dsymm(CblasColMajor, CblasLeft, uplo, static_cast<int>(output_rows), static_cast<int>(output_cols), 1.0,
                    diagonal_block.data(), lda, rhs.data(), ldb, beta, output.data(), ldc);
    }
}

} // namespace

template <typename Scalar>
auto HostFolded<Scalar>::apply_matrix(const Matrix& mat) const -> Matrix {
    return apply_matrix(ExecutionContext{}, mat);
}

template <typename Scalar>
auto HostFolded<Scalar>::apply_matrix(const ExecutionContext& context, const Matrix& mat) const -> Matrix {
    const Eigen::Index top_count = packed_triangles_.rows();
    const Eigen::Index bottom_count = mat.rows() - top_count;
    const auto top = mat.topRows(top_count);
    const auto bottom = mat.bottomRows(bottom_count);
    Matrix product(mat.rows(), mat.cols());

    // Each panel owns disjoint output rows; selfadjointView supplies the unstored triangle.
    // 128-row panels were measured slower on Apple: wider panels mean fewer,
    // larger backend calls (n=4096, 256 RHS columns: 71.3 -> 34.4 ms at 1 thread
    // and 57.8 -> 27.0 ms at 4, versus 1024 rows at 22.7/19.8 ms).
    constexpr Eigen::Index PANEL_WIDTH = 512;
    const Eigen::Index panel_count = (top_count + PANEL_WIDTH - 1) / PANEL_WIDTH;
    // Operator-owned threading: pin each OpenMP worker to single-threaded BLAS
    // so Accelerate does not spawn nested GCD threads inside the panel loop.
    const int panel_threads = context.num_threads > 0 ? context.num_threads : omp_get_max_threads();
    #pragma omp parallel num_threads(panel_threads)
    {
        const numeric_backend::ScopedSingleThreadBlas blas_guard;
        #pragma omp for schedule(static)
        for (Eigen::Index panel = 0; panel < panel_count; ++panel) {
            const Eigen::Index first = panel * PANEL_WIDTH;
            const Eigen::Index top_rows = std::min(PANEL_WIDTH, top_count - first);
            const Eigen::Index top_end = first + top_rows;
            auto top_output = product.middleRows(first, top_rows);
            const Eigen::Index bottom_rows = std::min(PANEL_WIDTH, bottom_count - first);
            MatrixView<Scalar> top_output_view(top_output.data(), top_output.rows(), top_output.cols(),
                                               top_output.outerStride());
            panel_gemm<Scalar>(cross_block_.block(0, first, bottom_count, top_rows), bottom, top_output_view,
                               Transpose::Yes, Transpose::No, Scalar(0));
            if (first > 0) {
                panel_gemm<Scalar>(packed_triangles_.block(first, 0, top_rows, first), top.topRows(first),
                                   top_output_view, Transpose::No, Transpose::No, Scalar(1));
            }
            panel_symm<Scalar>(packed_triangles_.block(first, first, top_rows, top_rows),
                               top.middleRows(first, top_rows), top_output_view, CblasLower, Scalar(1));
            if (top_end < top_count) {
                panel_gemm<Scalar>(packed_triangles_.block(top_end, first, top_count - top_end, top_rows),
                                   top.bottomRows(top_count - top_end), top_output_view, Transpose::Yes, Transpose::No,
                                   Scalar(1));
            }
            top_output.array() +=
                top.middleRows(first, top_rows).array().colwise() * diagonal_.segment(first, top_rows).array();

            if (bottom_rows == 0) continue; // Possible only for the final odd-n panel.
            const Eigen::Index bottom_end = first + bottom_rows;
            auto bottom_output = product.middleRows(top_count + first, bottom_rows);
            MatrixView<Scalar> bottom_output_view(bottom_output.data(), bottom_output.rows(), bottom_output.cols(),
                                                  bottom_output.outerStride());
            panel_gemm<Scalar>(cross_block_.middleRows(first, bottom_rows), top, bottom_output_view, Transpose::No,
                               Transpose::No, Scalar(0));
            if (first > 0) {
                panel_gemm<Scalar>(packed_triangles_.block(0, first, first, bottom_rows), bottom.topRows(first),
                                   bottom_output_view, Transpose::Yes, Transpose::No, Scalar(1));
            }
            panel_symm<Scalar>(packed_triangles_.block(first, first, bottom_rows, bottom_rows),
                               bottom.middleRows(first, bottom_rows), bottom_output_view, CblasUpper, Scalar(1));
            if (bottom_end < bottom_count) {
                panel_gemm<Scalar>(packed_triangles_.block(first, bottom_end, bottom_rows, bottom_count - bottom_end),
                                   bottom.bottomRows(bottom_count - bottom_end), bottom_output_view, Transpose::No,
                                   Transpose::No, Scalar(1));
            }
            bottom_output.array() += bottom.middleRows(first, bottom_rows).array().colwise() *
                                     diagonal_.segment(top_count + first, bottom_rows).array();
        }
    }
    return product;
}

// Both precisions are instantiated here so that users need only the header.
template class HostFolded<float>;
template class HostFolded<double>;

} // namespace gcta_linalg
