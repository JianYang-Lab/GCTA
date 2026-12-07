#include "HostFolded.h"
#include <omp.h>

#include <algorithm>

#if defined(__APPLE__)
#include "linalg/Gemm.h"
#endif

namespace gcta_linalg {

#if defined(__APPLE__)
namespace {

// K23: Eigen's own vectorized kernels miscompute these panel products with
// Apple Clang, so evaluate them through the linked GEMM backend (Accelerate on
// Apple). The views borrow the existing blocks, strides included; only the
// small symmetric diagonal blocks are materialized.
template <typename Scalar, typename Lhs, typename Rhs, typename Out>
void panel_gemm(const Lhs& lhs, const Rhs& rhs, Out& output, Transpose transpose_lhs, Transpose transpose_rhs,
                Scalar beta) {
    gemm(ExecutionContext{}, ConstMatrixView<Scalar>(lhs.data(), lhs.rows(), lhs.cols(), lhs.outerStride()),
         ConstMatrixView<Scalar>(rhs.data(), rhs.rows(), rhs.cols(), rhs.outerStride()),
         MatrixView<Scalar>(output.data(), output.rows(), output.cols(), output.outerStride()), transpose_lhs,
         transpose_rhs, Scalar(1), beta);
}

} // namespace
#endif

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
    constexpr Eigen::Index PANEL_WIDTH = 128;
    const Eigen::Index panel_count = (top_count + PANEL_WIDTH - 1) / PANEL_WIDTH;
    // Operator-owned threading only: the vendor BLAS configuration is untouched.
    const int panel_threads = context.num_threads > 0 ? context.num_threads : omp_get_max_threads();
    #pragma omp parallel for schedule(static) num_threads(panel_threads)
    for (Eigen::Index panel = 0; panel < panel_count; ++panel) {
        const Eigen::Index first = panel * PANEL_WIDTH;
        const Eigen::Index top_rows = std::min(PANEL_WIDTH, top_count - first);
        const Eigen::Index top_end = first + top_rows;
        auto top_output = product.middleRows(first, top_rows);
        const Eigen::Index bottom_rows = std::min(PANEL_WIDTH, bottom_count - first);
#if defined(__APPLE__)
        panel_gemm<Scalar>(cross_block_.block(0, first, bottom_count, top_rows), bottom, top_output, Transpose::Yes,
                           Transpose::No, Scalar(0));
        if (first > 0) {
            panel_gemm<Scalar>(packed_triangles_.block(first, 0, top_rows, first), top.topRows(first), top_output,
                               Transpose::No, Transpose::No, Scalar(1));
        }
        {
            const Matrix diagonal_block = packed_triangles_.block(first, first, top_rows, top_rows)
                                              .template selfadjointView<Eigen::Lower>()
                                              .toDenseMatrix();
            panel_gemm<Scalar>(diagonal_block, top.middleRows(first, top_rows), top_output, Transpose::No,
                               Transpose::No, Scalar(1));
        }
        if (top_end < top_count) {
            panel_gemm<Scalar>(packed_triangles_.block(top_end, first, top_count - top_end, top_rows),
                               top.bottomRows(top_count - top_end), top_output, Transpose::Yes, Transpose::No,
                               Scalar(1));
        }
        top_output.array() += top.middleRows(first, top_rows).array().colwise() * diagonal_.segment(first, top_rows).array();

        if (bottom_rows == 0) continue; // Possible only for the final odd-n panel.
        const Eigen::Index bottom_end = first + bottom_rows;
        auto bottom_output = product.middleRows(top_count + first, bottom_rows);
        panel_gemm<Scalar>(cross_block_.middleRows(first, bottom_rows), top, bottom_output, Transpose::No,
                           Transpose::No, Scalar(0));
        if (first > 0) {
            panel_gemm<Scalar>(packed_triangles_.block(0, first, first, bottom_rows), bottom.topRows(first),
                               bottom_output, Transpose::Yes, Transpose::No, Scalar(1));
        }
        {
            const Matrix diagonal_block = packed_triangles_.block(first, first, bottom_rows, bottom_rows)
                                              .template selfadjointView<Eigen::Upper>()
                                              .toDenseMatrix();
            panel_gemm<Scalar>(diagonal_block, bottom.middleRows(first, bottom_rows), bottom_output, Transpose::No,
                               Transpose::No, Scalar(1));
        }
        if (bottom_end < bottom_count) {
            panel_gemm<Scalar>(packed_triangles_.block(first, bottom_end, bottom_rows, bottom_count - bottom_end),
                               bottom.bottomRows(bottom_count - bottom_end), bottom_output, Transpose::No,
                               Transpose::No, Scalar(1));
        }
        bottom_output.array() += bottom.middleRows(first, bottom_rows).array().colwise() * diagonal_.segment(top_count + first, bottom_rows).array();
#else
        top_output.noalias() = cross_block_.block(0, first, bottom_count, top_rows).transpose() * bottom;
        if (first > 0) {
            // Read the preceding top block directly from the lower triangle.
            top_output.noalias() += packed_triangles_.block(first, 0, top_rows, first) * top.topRows(first);
        }
        top_output.noalias() += packed_triangles_.block(first, first, top_rows, top_rows)
                                    .template selfadjointView<Eigen::Lower>() *
                                top.middleRows(first, top_rows);
        if (top_end < top_count) {
            // Obtain the following top block by transposition.
            top_output.noalias() += packed_triangles_.block(top_end, first, top_count - top_end, top_rows)
                                        .transpose() *
                                    top.bottomRows(top_count - top_end);
        }
        // Packed diagonals are zero; add the diagonal contribution separately.
        top_output.array() += top.middleRows(first, top_rows).array().colwise() * diagonal_.segment(first, top_rows).array();

        if (bottom_rows == 0) continue; // Possible only for the final odd-n panel.
        const Eigen::Index bottom_end = first + bottom_rows;
        auto bottom_output = product.middleRows(top_count + first, bottom_rows);
        bottom_output.noalias() = cross_block_.middleRows(first, bottom_rows) * top;
        if (first > 0) {
            bottom_output.noalias() += packed_triangles_.block(0, first, first, bottom_rows).transpose() * bottom.topRows(first);
        }
        bottom_output.noalias() += packed_triangles_.block(first, first, bottom_rows, bottom_rows)
                                       .template selfadjointView<Eigen::Upper>() *
                                   bottom.middleRows(first, bottom_rows);
        if (bottom_end < bottom_count) {
            bottom_output.noalias() += packed_triangles_.block(first, bottom_end, bottom_rows, bottom_count - bottom_end) * bottom.bottomRows(bottom_count - bottom_end);
        }
        bottom_output.array() += bottom.middleRows(first, bottom_rows).array().colwise() * diagonal_.segment(top_count + first, bottom_rows).array();
#endif
    }
    return product;
}

// Both precisions are instantiated here so that users need only the header.
template class HostFolded<float>;
template class HostFolded<double>;

} // namespace gcta_linalg
