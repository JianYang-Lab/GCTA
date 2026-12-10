#include "infra/fortran_blas.h"

#include "BackendHooks.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace gcta_linalg {
namespace cpu {

void compute_ld_window(const ExecutionContext&, ConstMatrixView<double> current, ConstMatrixView<double> next,
                       double alpha, const std::vector<uint32_t>& band_sizes, const LdStripConsumer& on_strip) {
    int nr = static_cast<int>(current.rows());
    const int nc1 = static_cast<int>(current.cols());
    if (nr == 0 || nc1 == 0) return;

    const double* ptr1 = current.data();
    const double* ptr2 = next.cols() > 0 ? next.data() : nullptr;
    const int nc2 = static_cast<int>(next.cols());
    int ld1 = static_cast<int>(current.outer_stride());
    int ld2 = ptr2 ? static_cast<int>(next.outer_stride()) : nr;

    char trans = 'T';
    char notrans = 'N';
    char uplo = 'L';
    double zero = 0.0;

    constexpr int ROW_BLOCK = 64;
    std::vector<double> within_d(static_cast<std::size_t>(std::min(ROW_BLOCK, nc1)) * nc1);
    std::vector<float> within_f(within_d.size());
    std::vector<double> cross_d;
    std::vector<float> cross_f;

    for (int r0 = 0; r0 < nc1; r0 += ROW_BLOCK) {
        int br = std::min(ROW_BLOCK, nc1 - r0);
        int stride = nc1 - r0;
        const double* strip_geno = ptr1 + static_cast<std::size_t>(r0) * static_cast<std::size_t>(ld1);

        numeric_backend::syrk_call(&uplo, &trans, &br, &nr, &alpha, strip_geno, &ld1, &zero, within_d.data(), &stride);
        if (stride > br) {
            int tail = stride - br;
            numeric_backend::gemm_call(&trans, &notrans, &tail, &br, &nr, &alpha,
                                       strip_geno + static_cast<std::size_t>(br) * static_cast<std::size_t>(ld1), &ld1,
                                       strip_geno, &ld1, &zero, within_d.data() + br, &stride);
        }
        const std::size_t within_count = static_cast<std::size_t>(stride) * static_cast<std::size_t>(br);
        for (std::size_t idx = 0; idx < within_count; ++idx) {
            within_f[idx] = static_cast<float>(within_d[idx]);
        }

        int need = 0;
        if (ptr2) {
            for (int i = r0; i < r0 + br; ++i) {
                const uint32_t inside = static_cast<uint32_t>(nc1 - i);
                if (band_sizes[i] > inside) {
                    need = std::max(need, static_cast<int>(std::min<uint32_t>(band_sizes[i] - inside, nc2)));
                }
            }
        }
        if (need > 0) {
            const std::size_t cross_count = static_cast<std::size_t>(need) * static_cast<std::size_t>(br);
            cross_d.resize(cross_count);
            cross_f.resize(cross_count);
            numeric_backend::gemm_call(&trans, &notrans, &need, &br, &nr, &alpha, ptr2, &ld2, strip_geno, &ld1, &zero,
                                       cross_d.data(), &need);
            for (std::size_t idx = 0; idx < cross_count; ++idx) {
                cross_f[idx] = static_cast<float>(cross_d[idx]);
            }
        }
        on_strip(r0, br, stride, need, within_f.data(), need > 0 ? cross_f.data() : nullptr);
    }
}

} // namespace cpu
} // namespace gcta_linalg
