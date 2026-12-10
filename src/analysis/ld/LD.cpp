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

bool LD::chr_ends_ = false;
std::unique_ptr<double[]> LD::geno_buffer_[2];
int LD::cur_buffer_ = 0;
uint64_t LD::cur_buffer_offset_[2] = {0, 0};
uint32_t LD::num_indi_ = 0;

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

LD::LD(Geno* initial_geno, const Options& options) {
    this->geno_ = initial_geno;
    num_indi_ = geno_->pheno_->count_keep();
    window_ = options.window_kb_ * 1000;
    r2_ = options.r2_;
    cur_process_marker_index_ = 0;
    output_file_ = options.output_file_;
    execution_context_ = options.execution_context_;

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
    int cacl_index_buffer;
    if (geno_buffer_[!cur_buffer_]) {
        cacl_index_buffer = !cur_buffer_;
    } else {
        cacl_index_buffer = cur_buffer_;
    }
    int nr = num_indi_;
    int nc1 = cur_buffer_offset_[cacl_index_buffer] / nr;
    double alpha = 1.0 / (nr - 1);
    double* ptr1 = geno_buffer_[cacl_index_buffer].get();

    // GWAS LD is a band: only markers within the physical window are written.
    std::vector<uint32_t> band_sizes(nc1);
    for (int i = 0; i < nc1; i++) {
        band_sizes[i] = geno_->marker_->get_next_window_size(cur_process_marker_index_ + i, window_);
    }

    double* ptr2 = geno_buffer_[!cacl_index_buffer].get();
    const int nc2 = ptr2 ? cur_buffer_offset_[!cacl_index_buffer] / nr : 0;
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
    geno_buffer_[cacl_index_buffer].reset(nullptr);
    fflush(h_ld_);
}

void LD::read_geno(uint64_t* genobuf, int num_marker) {
    double* ptr = geno_buffer_[cur_buffer_].get();
    uint64_t cur_offset = cur_buffer_offset_[cur_buffer_];
    ptr += cur_offset;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < num_marker; i++) {
        geno_->make_marker_x(genobuf, i, ptr + i * num_indi_, true, true);
    }
    cur_buffer_offset_[cur_buffer_] += (uint64_t)num_marker * num_indi_;
}

void LD::process_main(const Options& options) {
    std::vector<std::function<void(uint64_t*, int)>> call_backs;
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
    uint32_t window = options.window_kb_ * 1000;
    uint32_t total_num_marker = marker.count_extract();
    uint32_t cur_index_marker = 0;
    call_backs.emplace_back(std::bind(&LD::read_geno, &ld, std::placeholders::_1, std::placeholders::_2));

    while (cur_index_marker < total_num_marker) {
        cur_buffer_ = !cur_buffer_;
        bool is_x;
        std::vector<uint32_t> indices1 = marker.get_next_window_index(cur_index_marker, window, chr_ends_, is_x);
        geno_buffer_[cur_buffer_].reset(new double[indices1.size() * num_indi_]);
        cur_buffer_offset_[cur_buffer_] = 0;
        geno.num_finished_markers_ = cur_index_marker;
        geno.init_async_buffer();
        geno.loop_64block(indices1, call_backs, false);
        cur_index_marker += indices1.size();

        // if another buffer is NA,  not chr ends and still in range;
        if ((!geno_buffer_[!cur_buffer_]) && (!chr_ends_)) {
            continue;
        }
        ld.calc_ld();
        LOGGER.p(0, fixed_to_string(cur_index_marker * 100.0 / total_num_marker, 2) + "% finished.");
    }
    // last block if not chr ends;
    if (geno_buffer_[cur_buffer_]) {
        ld.calc_ld();
    }
}
