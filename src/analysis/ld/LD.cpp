#include "analysis/ld/LD.h"

#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include "infra/Logger.h"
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
#include <functional>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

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
      execution_context_(options.execution_context_) {
    h_ld_ = fopen(output_file_.c_str(), "wb");
    if (!h_ld_) {
        LOGGER.e(0, "can't open " + output_file_ + " for writing.");
    }
}

LD::~LD() {
    fclose(h_ld_);
}

void LD::calc_ld() {
    // the current buffer
    const int calc_buf_idx = geno_buf_[!cur_buf_] ? !cur_buf_ : cur_buf_;
    int nr = num_indi_;
    int nc1 = cur_buf_offset_[calc_buf_idx] / nr;
    double alpha = 1.0 / (nr - 1);
    double* ptr1 = geno_buf_[calc_buf_idx].get();

    // GWAS LD is a band: only markers within the physical window are written.
    std::vector<uint32_t> band_sizes(nc1);
    for (int i = 0; i < nc1; i++) {
        band_sizes[i] = geno_->marker_->get_next_window_size(cur_process_marker_index_ + i, window_);
    }

    double* ptr2 = geno_buf_[!calc_buf_idx].get();
    const int nc2 = ptr2 ? cur_buf_offset_[!calc_buf_idx] / nr : 0;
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
    geno_buf_[calc_buf_idx].reset(nullptr);
    fflush(h_ld_);
}

void LD::read_geno(uint64_t* genobuf, int num_marker) {
    double* ptr = geno_buf_[cur_buf_].get();
    uint64_t cur_offset = cur_buf_offset_[cur_buf_];
    ptr += cur_offset;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < num_marker; i++) {
        geno_->make_marker_x(genobuf, i, ptr + i * num_indi_, true, true);
    }
    cur_buf_offset_[cur_buf_] += (uint64_t)num_marker * num_indi_;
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

    while (cur_index_marker < total_num_marker) {
        cur_buf_ = !cur_buf_;
        bool is_x;
        std::vector<uint32_t> indices1 = marker.get_next_window_index(cur_index_marker, window_, chr_ends_, is_x);
        geno_buf_[cur_buf_].reset(new double[indices1.size() * num_indi_]);
        cur_buf_offset_[cur_buf_] = 0;
        geno.num_finished_markers_ = cur_index_marker;
        geno.init_async_buffer();
        geno.loop_64block(indices1, call_backs, false);
        cur_index_marker += indices1.size();

        // if another buffer is NA, not chr ends and still in range;
        if ((!geno_buf_[!cur_buf_]) && (!chr_ends_)) {
            continue;
        }
        calc_ld();
        LOGGER.p(0, fixed_to_string(cur_index_marker * 100.0 / total_num_marker, 2) + "% finished.");
    }
    // last block if not chr ends;
    if (geno_buf_[cur_buf_]) {
        calc_ld();
    }
}
