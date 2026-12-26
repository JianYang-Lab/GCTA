#include "infra/numeric_backend.h"

#include "HostFolded.h"

#include <omp.h>

#include <algorithm>

namespace gcta_linalg {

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
    // Wider panels mean fewer, larger kernel calls; 512 rows keep the panel
    // loop balanced while the blocked products below stay cache friendly.
    constexpr Eigen::Index PANEL_WIDTH = 512;
    const Eigen::Index panel_count = (top_count + PANEL_WIDTH - 1) / PANEL_WIDTH;
    // Operator-owned threading: pin each OpenMP worker to single-threaded BLAS
    // or Eigen products so the panel loop does not spawn nested parallel teams.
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
        }
    }
    return product;
}

// Both precisions are instantiated here so that users need only the header.
template class HostFolded<float>;
template class HostFolded<double>;

} // namespace gcta_linalg
