#include "analysis/ld/LD.h"

#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include "infra/Logger.h"
#include "infra/aligned_memory.h"
#include "infra/fortran_blas.h"
#include "infra/string_utils.h"
#include "infra/vector_utils.h"

#include "linalg/Gemm.h"
#include "linalg/MatrixView.hpp"
#include "linalg/Syrk.h"

#include <omp.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

// One window read into the batch: offset_ is its first genotype column in the
// batch buffer (in doubles), end_index_ the extract index just past it.
struct WindowSpan {
    std::size_t offset_;
    int num_marker_;
    bool chr_ends_;
    uint32_t end_index_;
};

struct AlignedFree {
    void operator()(double* data) const {
        infra::aligned_free(data);
    }
};

using AlignedDoubles = std::unique_ptr<double, AlignedFree>;

void write_ld_rows(const double* within, const double* cross, int r0, int br, int nc1, int stride, int need,
                   bool has_next, const std::vector<uint32_t>& band_sizes, std::vector<float>& row, FILE* h_ld,
                   const std::string& output_file) {
    for (int j = 0; j < br; j++) {
        const int i = r0 + j;
        const uint32_t inside = nc1 - i;
        const uint32_t cur_size = has_next ? band_sizes[i] : inside;
        if (cur_size < inside || cur_size - inside > static_cast<uint32_t>(need)) {
            LOGGER.e(0, "inconsistent LD window boundaries.");
        }
        row.resize(cur_size);
        const double* in = within + static_cast<std::size_t>(j) * stride + j;
        for (uint32_t idx = 0; idx < inside; ++idx) row[idx] = static_cast<float>(in[idx]);
        if (cur_size > inside) {
            const double* outside = cross + static_cast<std::size_t>(j) * need;
            for (uint32_t idx = 0; idx < cur_size - inside; ++idx) {
                row[inside + idx] = static_cast<float>(outside[idx]);
            }
        }
        if (fwrite(&cur_size, sizeof(uint32_t), 1, h_ld) != 1 ||
            fwrite(row.data(), sizeof(float), cur_size, h_ld) != cur_size) {
            LOGGER.e(0, "can't write to " + output_file + ".");
        }
    }
}

} // namespace

LD::LD(Geno* initial_geno, const Options& options)
    : geno_(initial_geno),
      num_indi_(initial_geno->pheno_->count_keep()),
      window_(options.window_kb_ * 1000),
      r2_(options.r2_),
      output_file_(options.output_file_),
      batch_bytes_(options.batch_bytes_),
      execution_context_(options.execution_context_) {
    h_ld_ = fopen(output_file_.c_str(), "wb");
    if (!h_ld_) {
        LOGGER.e(0, "can't open " + output_file_ + " for writing.");
    }
}

LD::~LD() {
    // glibc drops the buffer of a failed flush and still lets fclose succeed,
    // so the error flag is the only trace of a lost write.
    const bool write_failed = ferror(h_ld_) != 0;
    const bool close_failed = fclose(h_ld_) != 0;
    if (write_failed || close_failed) LOGGER.e(0, "cannot write to the file [" + output_file_ + "].");
}

void LD::calc_ld(const double* window_geno, int num_window_marker, const double* next_geno, int num_next_marker) {
    int nr = num_indi_;
    int nc1 = num_window_marker;
    double alpha = 1.0 / (nr - 1);
    const double* ptr1 = window_geno;

    // GWAS LD is a band: only markers within the physical window are written.
    std::vector<uint32_t> band_sizes(nc1);
    for (int i = 0; i < nc1; i++) {
        band_sizes[i] = geno_->marker_->get_next_window_size(cur_process_marker_index_ + i, window_);
    }

    const double* ptr2 = next_geno;
    const int nc2 = ptr2 ? num_next_marker : 0;
    const bool use_cuda = execution_context_.backend == gcta_linalg::BackendKind::Cuda;
    const int row_block = use_cuda ? 1024 : 64;
    std::vector<double> within(static_cast<std::size_t>(std::min(row_block, nc1)) * nc1);
    std::vector<double> cross;
    std::vector<float> row;
    char trans = 'T', notrans = 'N', uplo = 'L';
    double zero = 0.0;

    for (int r0 = 0; r0 < nc1; r0 += row_block) {
        const int br = std::min(row_block, nc1 - r0);
        const int stride = nc1 - r0;
        const double* strip_geno = ptr1 + static_cast<std::size_t>(r0) * nr;
        const gcta_linalg::ConstMatrixView<double> strip_view(strip_geno, nr, br, nr);
        if (use_cuda) {
            const gcta_linalg::ConstMatrixView<double> full_view(strip_geno, nr, stride, nr);
            const gcta_linalg::MatrixView<double> within_view(within.data(), stride, br, stride);
            gcta_linalg::gemm(execution_context_, full_view, strip_view, within_view, gcta_linalg::Transpose::Yes,
                              gcta_linalg::Transpose::No, alpha, 0.0);
        } else {
            numeric_backend::syrk_call(&uplo, &trans, &br, &nr, &alpha, strip_geno, &nr, &zero, within.data(), &stride);
            if (stride > br) {
                int tail = stride - br;
                numeric_backend::gemm_call(&trans, &notrans, &tail, &br, &nr, &alpha,
                                           strip_geno + static_cast<std::size_t>(br) * nr, &nr, strip_geno, &nr, &zero,
                                           within.data() + br, &stride);
            }
        }
        int need = 0;
        if (ptr2) {
            for (int i = r0; i < r0 + br; i++) {
                const uint32_t inside = nc1 - i;
                if (band_sizes[i] > inside) {
                    need = std::max(need, static_cast<int>(std::min<uint32_t>(band_sizes[i] - inside, nc2)));
                }
            }
        }
        if (need) {
            cross.resize(static_cast<std::size_t>(need) * br);
            const gcta_linalg::ConstMatrixView<double> next_view(ptr2, nr, need, nr);
            const gcta_linalg::MatrixView<double> cross_view(cross.data(), need, br, need);
            gcta_linalg::gemm(execution_context_, next_view, strip_view, cross_view, gcta_linalg::Transpose::Yes,
                              gcta_linalg::Transpose::No, alpha, 0.0);
        }
        write_ld_rows(within.data(), cross.data(), r0, br, nc1, stride, need, ptr2 != nullptr, band_sizes, row, h_ld_,
                      output_file_);
    }
    cur_process_marker_index_ += nc1;
    fflush(h_ld_);
}

void LD::read_geno(uint64_t* genobuf, int num_marker) {
    double* ptr = batch_buf_ + batch_offset_;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < num_marker; i++) {
        geno_->make_marker_x(genobuf, i, ptr + i * num_indi_, true, true);
    }
    batch_offset_ += (uint64_t)num_marker * num_indi_;
}

void LD::process_main(const Options& options) {
    Pheno pheno;
    Marker marker;
    Geno geno(&pheno, &marker);
    geno.init_keep();
    geno.a1_freq_.resize(marker.count_extract());
    geno.count_markers_.resize(marker.count_extract());
    geno.init_async_buffer();
    if (!geno.filter_maf()) {
        std::vector<std::function<void(uint64_t*, int)>> freq_call_backs;
        freq_call_backs.emplace_back(std::bind(&Geno::freq64, &geno, std::placeholders::_1, std::placeholders::_2));
        geno.loop_64block(marker.get_extract_index(), freq_call_backs);
        geno.reset_loop();
        geno.init_async_buffer();
    }

    LD ld(&geno, options);

    LOGGER.i(0, "Generating LD matrix...");
    ld.run(geno, marker);
}

void LD::run(Geno& geno, Marker& marker) {
    std::vector<std::function<void(uint64_t*, int)>> call_backs;
    call_backs.emplace_back(std::bind(&LD::read_geno, this, std::placeholders::_1, std::placeholders::_2));
    const uint32_t total_num_marker = marker.count_extract();
    uint32_t cur_index_marker = 0;
    // Windows are never split, so a batch ends past the budget at the latest
    // with the window that crossed it; always keep room for one marker.
    const std::size_t markers_per_batch =
        std::max<std::size_t>(1, batch_bytes_ / (static_cast<std::size_t>(num_indi_) * sizeof(double)));

    // The last window read in a batch but not processed yet. It stays in the
    // batch buffer and is moved to its front before the next read, where it
    // plays the part of the already-buffered previous window.
    int carry_num_marker = 0;
    std::size_t carry_offset = 0;
    bool is_x = false;
    // Reused across batches: freeing and re-faulting a budget-sized buffer on
    // every batch costs more than the batch's own work at several threads.
    AlignedDoubles batch_geno;
    std::size_t batch_capacity = 0;

    while (cur_index_marker < total_num_marker) {
        const uint32_t batch_start = cur_index_marker;
        std::vector<uint32_t> batch_indices;
        std::vector<WindowSpan> windows;
        std::size_t num_batch_marker = static_cast<std::size_t>(carry_num_marker);
        while (cur_index_marker < total_num_marker) {
            std::vector<uint32_t> indices = marker.get_next_window_index(cur_index_marker, window_, chr_ends_, is_x);
            const std::size_t window_offset =
                (static_cast<std::size_t>(carry_num_marker) + batch_indices.size()) * num_indi_;
            batch_indices.insert(batch_indices.end(), indices.begin(), indices.end());
            cur_index_marker += static_cast<uint32_t>(indices.size());
            windows.push_back(WindowSpan{window_offset, static_cast<int>(indices.size()), chr_ends_, cur_index_marker});
            num_batch_marker += indices.size();
            if (num_batch_marker >= markers_per_batch) break;
        }

        const std::size_t batch_marker_count = static_cast<std::size_t>(carry_num_marker) + batch_indices.size();
        const std::size_t batch_size = batch_marker_count * num_indi_;
        const std::size_t carry_size = static_cast<std::size_t>(carry_num_marker) * num_indi_;
        if (batch_size > batch_capacity) {
            double* allocated = nullptr;
            if (infra::aligned_alloc(reinterpret_cast<void**>(&allocated), 64, batch_size * sizeof(double)) != 0) {
                LOGGER.e(0, "can't allocate enough memory to read genotype.");
            }
            AlignedDoubles grown(allocated);
            if (carry_size > 0) std::copy(batch_geno.get() + carry_offset, batch_geno.get() + carry_offset + carry_size,
                                          grown.get());
            batch_geno = std::move(grown);
            batch_capacity = batch_size;
        } else if (carry_size > 0 && carry_offset != 0) {
            std::memmove(batch_geno.get(), batch_geno.get() + carry_offset, carry_size * sizeof(double));
        }
        double* batch = batch_geno.get();
        int prev_num_marker = carry_num_marker;
        const double* prev_geno = prev_num_marker > 0 ? batch : nullptr;

        geno.num_finished_markers_ = static_cast<int>(batch_start);
        batch_buf_ = batch;
        batch_offset_ = static_cast<uint64_t>(prev_num_marker) * num_indi_;
        geno.loop_64block(batch_indices, call_backs, false);

        // The per-window order of the original reader is preserved inside the
        // batch: a window is processed with its successor as cross-window
        // partner, alone when it ends its chromosome and no window is buffered,
        // and the last window of a non-final batch is carried over. Progress
        // lines therefore stay at the same points; do not reorder this.
        for (const WindowSpan& span : windows) {
            const double* window_geno = batch + span.offset_;
            if (prev_geno) {
                calc_ld(prev_geno, prev_num_marker, window_geno, span.num_marker_);
                LOGGER.p(0, fixed_to_string(span.end_index_ * 100.0 / total_num_marker, 2) + "% finished.");
                prev_geno = window_geno;
                prev_num_marker = span.num_marker_;
            } else if (span.chr_ends_) {
                calc_ld(window_geno, span.num_marker_, nullptr, 0);
                LOGGER.p(0, fixed_to_string(span.end_index_ * 100.0 / total_num_marker, 2) + "% finished.");
            } else {
                prev_geno = window_geno;
                prev_num_marker = span.num_marker_;
            }
        }
        if (prev_geno) {
            if (cur_index_marker < total_num_marker) {
                carry_num_marker = prev_num_marker;
                carry_offset = static_cast<std::size_t>(prev_geno - batch);
            } else {
                calc_ld(prev_geno, prev_num_marker, nullptr, 0);
            }
        }
        batch_buf_ = nullptr;
    }
}
