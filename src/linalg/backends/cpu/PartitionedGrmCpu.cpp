#include "infra/numeric_backend.h"

#include "BackendHooks.h"

#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

namespace gcta_linalg {
namespace cpu {
namespace {

int narrow_fortran_int(Eigen::Index value, const char* name) {
    if (value > static_cast<Eigen::Index>(std::numeric_limits<int>::max())) {
        throw std::overflow_error(std::string("PartitionedGrmAccumulator(cpu): ") + name +
                                  " exceeds the 32-bit BLAS index range");
    }
    return static_cast<int>(value);
}

// CPU partitioned GRM accumulator: delegates directly to numeric_backend::dsyrk
// and numeric_backend::dgemm so the legacy GCTA_NUMERIC_BACKEND=openblas
// runtime override, the linkage audit (dsyrk/dgemm), and byte-identity against
// GCTA_LEGACY_REFERENCE are all preserved without extra copies.
class HostPartitionedGrmAccumulator final : public PartitionedGrmAccumulator {
  public:
    HostPartitionedGrmAccumulator(Eigen::Index part_first, Eigen::Index part_rows, MatrixView<double> host_grm)
        : part_first_(part_first),
          part_rows_(part_rows),
          total_samples_(part_first + part_rows),
          host_grm_(host_grm) {
        (void)narrow_fortran_int(part_first_, "part_first");
        (void)narrow_fortran_int(part_rows_, "part_rows");
        (void)narrow_fortran_int(total_samples_, "total_samples");
        (void)narrow_fortran_int(host_grm_.outer_stride(), "host_grm.outer_stride");
    }

    void accumulate(ConstMatrixView<double> markers) override {
        if (markers.rows() != total_samples_) {
            throw std::invalid_argument("PartitionedGrmAccumulator(cpu): markers rows do not match total_samples");
        }
        if (part_rows_ == 0 || markers.cols() == 0) return;

        const int num_part = static_cast<int>(part_rows_);
        const int num_total = static_cast<int>(total_samples_);
        const int s_n = static_cast<int>(part_first_);
        const int num_markers = narrow_fortran_int(markers.cols(), "markers.cols");
        const int lda = narrow_fortran_int(markers.outer_stride(), "markers.outer_stride");
        const int ldc = static_cast<int>(host_grm_.outer_stride());

        char notrans = 'N';
        char trans = 'T';
        char uplo = 'L';
        double alpha = 1.0;
        double beta = 1.0;

        if (part_first_ == 0) {
            numeric_backend::dsyrk(&uplo, &notrans, &num_total, &num_markers, &alpha, markers.data(), &lda, &beta,
                                   host_grm_.data(), &ldc);
        } else {
            const double* part_markers = markers.data() + part_first_;
            numeric_backend::dgemm(&notrans, &trans, &num_part, &s_n, &num_markers, &alpha, part_markers, &lda,
                                   markers.data(), &lda, &beta, host_grm_.data(), &ldc);
            double* diag_start = host_grm_.data() + part_first_ * host_grm_.outer_stride();
            numeric_backend::dsyrk(&uplo, &notrans, &num_part, &num_markers, &alpha, part_markers, &lda, &beta,
                                   diag_start, &ldc);
        }
    }

    void finish(MatrixView<double>) override {
        // Host accumulation updates host_grm_ in place; nothing to download.
    }

  private:
    Eigen::Index part_first_ = 0;
    Eigen::Index part_rows_ = 0;
    Eigen::Index total_samples_ = 0;
    MatrixView<double> host_grm_;
};

} // namespace

std::unique_ptr<PartitionedGrmAccumulator> make_partitioned_grm_accumulator(const ExecutionContext&,
                                                                            Eigen::Index part_first,
                                                                            Eigen::Index part_rows,
                                                                            MatrixView<double> host_grm) {
    return std::make_unique<HostPartitionedGrmAccumulator>(part_first, part_rows, host_grm);
}

} // namespace cpu
} // namespace gcta_linalg
