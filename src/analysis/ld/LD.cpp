#include "analysis/ld/LD.h"

#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include "infra/Logger.h"
#include "infra/fortran_blas.h"
#include "infra/string_utils.h"
#include "infra/vector_utils.h"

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

std::map<std::string, std::string> LD::options_;
std::map<std::string, int> LD::options_i_;
std::vector<std::string> LD::process_functions_;
bool LD::chr_ends_ = false;
std::unique_ptr<double[]> LD::geno_buffer_[2];
int LD::cur_buffer_ = 0;
uint64_t LD::cur_buffer_offset_[2] = {0, 0};
uint32_t LD::num_indi_ = 0;

LD::LD(Geno* initial_geno) {
    this->geno_ = initial_geno;
    num_indi_ = geno_->pheno_->count_keep();
    ld_window_ = options_i_["LD_window"] * 1000;
    is_r2_ = false;
    cur_process_marker_index_ = 0;
    if (options_["method"] == "r2") {
        is_r2_ = true;
    }

    h_ld_ = fopen(options_["out"].c_str(), "wb");
    if (!h_ld_) {
        LOGGER.e(0, "can't open " + options_["out"] + " for writing.");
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
    char trans = 'T', notrans = 'N', uplo = 'L';
    double zero = 0.0;
    int nr = num_indi_;
    int nc1 = cur_buffer_offset_[cacl_index_buffer] / nr;
    double alpha = 1.0 / (nr - 1);
    double* ptr1 = geno_buffer_[cacl_index_buffer].get();

    // GWAS LD is a band: only markers within the physical window are written.
    std::vector<uint32_t> band_sizes(nc1);
    for (int i = 0; i < nc1; i++) {
        band_sizes[i] = geno_->marker_->get_next_window_size(cur_process_marker_index_ + i, ld_window_);
    }

    double* ptr2 = geno_buffer_[!cacl_index_buffer].get();
    const int nc2 = ptr2 ? cur_buffer_offset_[!cacl_index_buffer] / nr : 0;
    const int row_block = 64;
    std::vector<double> within(static_cast<size_t>(std::min(row_block, nc1)) * nc1);
    std::vector<double> cross;
    std::vector<float> row;
    auto multiply = [&](int rows, int cols, const double* left, const double* right,
                        double* result, int stride) {
#if GCTA_CPU_x86
        dgemm(&trans, &notrans, &rows, &cols, &nr, &alpha, left, &nr, right, &nr, &zero, result, &stride);
#else
        dgemm_(&trans, &notrans, &rows, &cols, &nr, &alpha, left, &nr, right, &nr, &zero, result, &stride);
#endif
    };
    for (int r0 = 0; r0 < nc1; r0 += row_block) {
        const int br = std::min(row_block, nc1 - r0);
        const int stride = nc1 - r0;
        const double* strip_geno = ptr1 + static_cast<size_t>(r0) * nr;
#if GCTA_CPU_x86
        dsyrk(&uplo, &trans, &br, &nr, &alpha, strip_geno, &nr, &zero, within.data(), &stride);
#else
        dsyrk_(&uplo, &trans, &br, &nr, &alpha, strip_geno, &nr, &zero, within.data(), &stride);
#endif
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
                LOGGER.e(0, "can't write to " + options_["out"] + ".");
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

int LD::register_option(std::map<std::string, std::vector<std::string>>& options_in) {
    int ret_val = 0;
    options_["out"] = options_in["out"][0] + ".zld";

    std::string cur_flag = "--ld-matrix";
    if (options_in.find(cur_flag) != options_in.end()) {
        process_functions_.emplace_back("ld_matrix");
        ret_val++;
        options_in.erase(cur_flag);
    }

    // get the calculation methods, defalut LD r;
    options_["method"] = "r";
    cur_flag = "--r";
    if (options_in.find(cur_flag) != options_in.end()) {
        options_["method"] = "r";
        options_in.erase(cur_flag);
    }

    cur_flag = "--r2";
    if (options_in.find(cur_flag) != options_in.end()) {
        options_["method"] = "r2";
        options_in.erase(cur_flag);
    }

    // set the LD window size Kb
    options_i_["LD_window"] = 1000;
    cur_flag = "--ld-wind";
    if (options_in.find(cur_flag) != options_in.end()) {
        if (options_in[cur_flag].size() == 1) {
            try {
                options_i_["LD_window"] = std::stoi(options_in[cur_flag][0]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "LD window is not an integer.");
            }
        }
        options_in.erase(cur_flag);
    }

    return ret_val;
}

void LD::process_main() {
    std::vector<std::function<void(uint64_t*, int)>> call_backs;
    for (auto& process_function : process_functions_) {
        if (process_function == "ld_matrix") {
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

            LD ld(&geno);

            LOGGER.i(0, "Generating LD matrix...");
            uint32_t window = options_i_["LD_window"] * 1000;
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
    }
}
