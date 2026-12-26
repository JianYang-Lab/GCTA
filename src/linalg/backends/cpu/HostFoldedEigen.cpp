#include "infra/numeric_backend.h"

#include "HostFolded.h"

#include <omp.h>

#include <algorithm>

namespace gcta_linalg {
namespace {

// ScopedSingleThreadBlas pins only the OpenMP task ICV (omp_get_max_threads).
// Once a caller has called Eigen::setNbThreads(n>0), Parallelizer.h stores n in a
// process-wide non-atomic static that nbThreads() returns instead of the task ICV,
// so parallelize_gemm still enters its parallel session from a size-1 panel team
// (and launches inner teams). Writing that static from apply would race with
// unrelated threads reading nbThreads() and clobber their thread count.
// Call general_matrix_matrix_product directly with info=nullptr instead: that is
// the exact serial branch parallelize_gemm executes at threads==1, with the same
// num_threads=1 cache blocking and gebp kernel (dst += lhs * rhs), and it neither
// reads nbThreads() nor opens an OpenMP region. Under EIGEN_USE_BLAS/MKL the same
// entry dispatches to the BLAS gemm specialization, which ScopedSingleThreadBlas
// pins per worker through thread-local MKL_Set_Num_Threads_Local(1).
template <typename Dst, typename Lhs, typename Rhs>
void serial_gemm_accumulate(Dst& dst, const Lhs& lhs_expression, const Rhs& rhs_expression) {
    if (dst.rows() == 0 || dst.cols() == 0 || lhs_expression.cols() == 0) return;

    using LhsBlasTraits = Eigen::internal::blas_traits<Lhs>;
    using RhsBlasTraits = Eigen::internal::blas_traits<Rhs>;
    using ActualLhsType = typename LhsBlasTraits::DirectLinearAccessType;
    using ActualRhsType = typename RhsBlasTraits::DirectLinearAccessType;
    using ActualLhsCleaned = typename Eigen::internal::remove_all<ActualLhsType>::type;
    using ActualRhsCleaned = typename Eigen::internal::remove_all<ActualRhsType>::type;
    using Scalar = typename Dst::Scalar;
    using BlockingType = Eigen::internal::gemm_blocking_space<
        (Dst::Flags & Eigen::RowMajorBit) ? Eigen::RowMajor : Eigen::ColMajor, typename Lhs::Scalar,
        typename Rhs::Scalar, Dst::MaxRowsAtCompileTime, Dst::MaxColsAtCompileTime, Eigen::Dynamic>;
    using Gemm = Eigen::internal::general_matrix_matrix_product<
        Eigen::Index, typename Lhs::Scalar,
        (ActualLhsCleaned::Flags & Eigen::RowMajorBit) ? Eigen::RowMajor : Eigen::ColMajor,
        bool(LhsBlasTraits::NeedToConjugate), typename Rhs::Scalar,
        (ActualRhsCleaned::Flags & Eigen::RowMajorBit) ? Eigen::RowMajor : Eigen::ColMajor,
        bool(RhsBlasTraits::NeedToConjugate),
        (Dst::Flags & Eigen::RowMajorBit) ? Eigen::RowMajor : Eigen::ColMajor, Dst::InnerStrideAtCompileTime>;

    typename Eigen::internal::add_const_on_value_type<ActualLhsType>::type lhs =
        LhsBlasTraits::extract(lhs_expression);
    typename Eigen::internal::add_const_on_value_type<ActualRhsType>::type rhs =
        RhsBlasTraits::extract(rhs_expression);
    BlockingType blocking(dst.rows(), dst.cols(), lhs.cols(), 1, true);
    Gemm::run(dst.rows(), dst.cols(), lhs.cols(), &lhs.coeffRef(0, 0), lhs.outerStride(), &rhs.coeffRef(0, 0),
              rhs.outerStride(), &dst.coeffRef(0, 0), dst.innerStride(), dst.outerStride(), Scalar(1), blocking,
              nullptr);
}

template <typename Dst, typename Lhs, typename Rhs>
void serial_gemm_assign(Dst& dst, const Lhs& lhs_expression, const Rhs& rhs_expression) {
    dst.setZero();
    serial_gemm_accumulate(dst, lhs_expression, rhs_expression);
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
    // Wider panels mean fewer, larger kernel calls; 512 rows keep the panel
    // loop balanced while the blocked products below stay cache friendly.
    constexpr Eigen::Index PANEL_WIDTH = 512;
    const Eigen::Index panel_count = (top_count + PANEL_WIDTH - 1) / PANEL_WIDTH;
    // Operator-owned threading: pin each OpenMP worker to single-threaded BLAS
    // (for the BLAS product specializations) and keep general Eigen products on
    // the explicit serial path above so no worker spawns nested parallel teams
    // even when the caller set Eigen::setNbThreads(n>0). SelfadjointView products
    // never enter parallelize_gemm either: product_selfadjoint_matrix runs a
    // serial internal kernel or the BLAS dsymm/ssymm specialization above.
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
            serial_gemm_assign(top_output, cross_block_.block(0, first, bottom_count, top_rows).transpose(), bottom);
            if (first > 0) {
                // Read the preceding top block directly from the lower triangle.
                serial_gemm_accumulate(top_output, packed_triangles_.block(first, 0, top_rows, first), top.topRows(first));
            }
            top_output.noalias() += packed_triangles_.block(first, first, top_rows, top_rows)
                                        .template selfadjointView<Eigen::Lower>() *
                                    top.middleRows(first, top_rows);
            if (top_end < top_count) {
                // Obtain the following top block by transposition.
                serial_gemm_accumulate(top_output,
                                       packed_triangles_.block(top_end, first, top_count - top_end, top_rows).transpose(),
                                       top.bottomRows(top_count - top_end));
            }
            // Packed diagonals are zero; add the diagonal contribution separately.
            top_output.array() += top.middleRows(first, top_rows).array().colwise() * diagonal_.segment(first, top_rows).array();

            if (bottom_rows == 0) continue; // Possible only for the final odd-n panel.
            const Eigen::Index bottom_end = first + bottom_rows;
            auto bottom_output = product.middleRows(top_count + first, bottom_rows);
            serial_gemm_assign(bottom_output, cross_block_.middleRows(first, bottom_rows), top);
            if (first > 0) {
                serial_gemm_accumulate(bottom_output, packed_triangles_.block(0, first, first, bottom_rows).transpose(),
                                       bottom.topRows(first));
            }
            bottom_output.noalias() += packed_triangles_.block(first, first, bottom_rows, bottom_rows)
                                           .template selfadjointView<Eigen::Upper>() *
                                       bottom.middleRows(first, bottom_rows);
            if (bottom_end < bottom_count) {
                serial_gemm_accumulate(bottom_output,
                                       packed_triangles_.block(first, bottom_end, bottom_rows, bottom_count - bottom_end),
                                       bottom.bottomRows(bottom_count - bottom_end));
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
