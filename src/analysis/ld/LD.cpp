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

template <typename T>
struct StaticCastFunc {
    template <typename T1>
    T operator()(const T1& value) const {
        return static_cast<T>(value);
    }
};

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

    if (execution_context_.backend == gcta_linalg::BackendKind::Cuda) {
        // On CUDA, evaluate the full window correlations in FP32 (matching the
        // float .zld output format) with coarse blocks to amortize PCIe/launch
        // overhead; fails loudly when GCTA_ENABLE_CUDA is OFF.
        const float alpha_f = static_cast<float>(alpha);
        std::vector<float> buf1_f(static_cast<std::size_t>(nr) * static_cast<std::size_t>(nc1));
        for (std::size_t idx = 0; idx < buf1_f.size(); ++idx) {
            buf1_f[idx] = static_cast<float>(ptr1[idx]);
        }
        std::vector<float> buf2_f;
        if (ptr2 && nc2 > 0) {
            buf2_f.resize(static_cast<std::size_t>(nr) * static_cast<std::size_t>(nc2));
            for (std::size_t idx = 0; idx < buf2_f.size(); ++idx) {
                buf2_f[idx] = static_cast<float>(ptr2[idx]);
            }
        }
        const int row_block = 1024;
        std::vector<float> within(static_cast<std::size_t>(std::min(row_block, nc1)) * nc1);
        std::vector<float> cross;
        std::vector<float> row;
        for (int r0 = 0; r0 < nc1; r0 += row_block) {
            const int br = std::min(row_block, nc1 - r0);
            const int stride = nc1 - r0;
            const float* strip_geno = buf1_f.data() + static_cast<std::size_t>(r0) * nr;
            gcta_linalg::ConstMatrixView<float> full_view(strip_geno, nr, stride, nr);
            gcta_linalg::ConstMatrixView<float> strip_view(strip_geno, nr, br, nr);
            gcta_linalg::MatrixView<float> within_view(within.data(), stride, br, stride);
            gcta_linalg::gemm(execution_context_, full_view, strip_view, within_view, gcta_linalg::Transpose::Yes,
                              gcta_linalg::Transpose::No, alpha_f, 0.0f);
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
                gcta_linalg::ConstMatrixView<float> next_view(buf2_f.data(), nr, need, nr);
                gcta_linalg::MatrixView<float> cross_view(cross.data(), need, br, need);
                gcta_linalg::gemm(execution_context_, next_view, strip_view, cross_view, gcta_linalg::Transpose::Yes,
                                  gcta_linalg::Transpose::No, alpha_f, 0.0f);
            }
            for (int j = 0; j < br; j++) {
                const int i = r0 + j;
                const uint32_t inside = nc1 - i;
                const uint32_t cur_size = ptr2 ? band_sizes[i] : inside;
                if (cur_size < inside || cur_size - inside > static_cast<uint32_t>(need)) {
                    LOGGER.e(0, "inconsistent LD window boundaries.");
                }
                row.resize(cur_size);
                const float* in = within.data() + static_cast<std::size_t>(j) * stride + j;
                std::copy(in, in + inside, row.data());
                if (cur_size > inside) {
                    const float* outside = cross.data() + static_cast<std::size_t>(j) * need;
                    std::copy(outside, outside + (cur_size - inside), row.data() + inside);
                }
                if (fwrite(&cur_size, sizeof(uint32_t), 1, h_ld_) != 1 ||
                    fwrite(row.data(), sizeof(float), cur_size, h_ld_) != cur_size) {
                    LOGGER.e(0, "can't write to " + output_file_ + ".");
                }
            }
        }
        cur_process_marker_index_ += nc1;
        geno_buffer_[cacl_index_buffer].reset(nullptr);
        fflush(h_ld_);
        return;
    }

    char trans = 'T', notrans = 'N', uplo = 'L';
    double zero = 0.0;
    const int row_block = 64;
    std::vector<double> within(static_cast<size_t>(std::min(row_block, nc1)) * nc1);
    std::vector<double> cross;
    std::vector<float> row;
    auto multiply = [&](int rows, int cols, const double* left, const double* right,
                        double* result, int stride) {
        numeric_backend::gemm_call(&trans, &notrans, &rows, &cols, &nr, &alpha, left, &nr, right, &nr, &zero, result,
                                   &stride);
    };
    for (int r0 = 0; r0 < nc1; r0 += row_block) {
        const int br = std::min(row_block, nc1 - r0);
        const int stride = nc1 - r0;
        const double* strip_geno = ptr1 + static_cast<size_t>(r0) * nr;
        numeric_backend::syrk_call(&uplo, &trans, &br, &nr, &alpha, strip_geno, &nr, &zero, within.data(), &stride);
        if (stride > br) {
            multiply(stride - br, br, strip_geno + static_cast<size_t>(br) * nr,
                     strip_geno, within.data() + br, stride);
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
            cross.resize(static_cast<size_t>(need) * br);
            multiply(need, br, ptr2, strip_geno, cross.data(), need);
        }
        for (int j = 0; j < br; j++) {
            const int i = r0 + j;
            const uint32_t inside = nc1 - i;
            const uint32_t cur_size = ptr2 ? band_sizes[i] : inside;
            if (cur_size < inside || cur_size - inside > static_cast<uint32_t>(need)) {
                LOGGER.e(0, "inconsistent LD window boundaries.");
            }
            row.resize(cur_size);
            const double* in = within.data() + static_cast<size_t>(j) * stride + j;
            std::transform(in, in + inside, row.data(), StaticCastFunc<float>());
            if (cur_size > inside) {
                const double* outside = cross.data() + static_cast<size_t>(j) * need;
                std::transform(outside, outside + (cur_size - inside), row.data() + inside, StaticCastFunc<float>());
            }
            if (fwrite(&cur_size, sizeof(uint32_t), 1, h_ld_) != 1 ||
                fwrite(row.data(), sizeof(float), cur_size, h_ld_) != cur_size) {
                LOGGER.e(0, "can't write to " + output_file_ + ".");
            }
        }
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
