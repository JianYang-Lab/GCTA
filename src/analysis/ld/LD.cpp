#include "analysis/ld/LD.h"

#include "individual/Geno.h"
#include "individual/Marker.h"
#include "individual/Pheno.h"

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

std::map<std::string, std::string> LD::options;
std::map<std::string, int> LD::options_i;
std::vector<std::string> LD::processFunctions;
bool LD::chr_ends = false;
std::unique_ptr<double[]> LD::geno_buffer[2];
int LD::cur_buffer = 0;
uint64_t LD::cur_buffer_offset[2] = {0, 0};
uint32_t LD::num_indi = 0;

LD::LD(Geno* initial_geno) {
    this->geno = initial_geno;
    num_indi = geno->pheno->count_keep();
    ld_window = options_i["LD_window"] * 1000;
    is_r2 = false;
    cur_process_marker_index = 0;
    if (options["method"] == "r2") {
        is_r2 = true;
    }

    h_ld = fopen(options["out"].c_str(), "wb");
    if (!h_ld) {
        LOGGER.e(0, "can't open " + options["out"] + " for writing.");
    }
}

LD::~LD() {
    fclose(h_ld);
}

template <typename T>
struct static_cast_func {
    template <typename T1>
    T operator()(const T1& value) const {
        return static_cast<T>(value);
    }
};

void LD::calcLD() {
    // the current buffer
    int cacl_index_buffer;
    if (geno_buffer[!cur_buffer]) {
        cacl_index_buffer = !cur_buffer;
    } else {
        cacl_index_buffer = cur_buffer;
    }
    char trans = 'T', notrans = 'N', uplo = 'L';
    double zero = 0.0;
    int nr = num_indi;
    int nc1 = cur_buffer_offset[cacl_index_buffer] / nr;
    double alpha = 1.0 / (nr - 1);
    double* ptr1 = geno_buffer[cacl_index_buffer].get();

    // GWAS LD is a band: only markers within the physical window are written.
    std::vector<uint32_t> band_sizes(nc1);
    for (int i = 0; i < nc1; i++) {
        band_sizes[i] = geno->marker->getNextWindowSize(cur_process_marker_index + i, ld_window);
    }

    double* ptr2 = geno_buffer[!cacl_index_buffer].get();
    const int nc2 = ptr2 ? cur_buffer_offset[!cacl_index_buffer] / nr : 0;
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
            std::transform(in, in + inside, row.data(), static_cast_func<float>());
            if (cur_size > inside) {
                const double* outside = cross.data() + static_cast<size_t>(j) * need;
                std::transform(outside, outside + (cur_size - inside), row.data() + inside, static_cast_func<float>());
            }
            if (fwrite(&cur_size, sizeof(uint32_t), 1, h_ld) != 1 ||
                fwrite(row.data(), sizeof(float), cur_size, h_ld) != cur_size) {
                LOGGER.e(0, "can't write to " + options["out"] + ".");
            }
        }
    }
    cur_process_marker_index += nc1;
    geno_buffer[cacl_index_buffer].reset(nullptr);
    fflush(h_ld);
}

void LD::readGeno(uint64_t* genobuf, int num_marker) {
    double* ptr = geno_buffer[cur_buffer].get();
    uint64_t cur_offset = cur_buffer_offset[cur_buffer];
    ptr += cur_offset;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < num_marker; i++) {
        geno->makeMarkerX(genobuf, i, ptr + i * num_indi, true, true);
    }
    cur_buffer_offset[cur_buffer] += (uint64_t)num_marker * num_indi;
}

int LD::registerOption(std::map<std::string, std::vector<std::string>>& options_in) {
    int ret_val = 0;
    options["out"] = options_in["out"][0] + ".zld";

    std::string curFlag = "--ld-matrix";
    if (options_in.find(curFlag) != options_in.end()) {
        processFunctions.emplace_back("ld_matrix");
        ret_val++;
        options_in.erase(curFlag);
    }

    // get the calculation methods, defalut LD r;
    options["method"] = "r";
    curFlag = "--r";
    if (options_in.find(curFlag) != options_in.end()) {
        options["method"] = "r";
        options_in.erase(curFlag);
    }

    curFlag = "--r2";
    if (options_in.find(curFlag) != options_in.end()) {
        options["method"] = "r2";
        options_in.erase(curFlag);
    }

    // set the LD window size Kb
    options_i["LD_window"] = 1000;
    curFlag = "--ld-wind";
    if (options_in.find(curFlag) != options_in.end()) {
        if (options_in[curFlag].size() == 1) {
            try {
                options_i["LD_window"] = std::stoi(options_in[curFlag][0]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "LD window is not an integer.");
            }
        }
        options_in.erase(curFlag);
    }

    return ret_val;
}

void LD::processMain() {
    std::vector<std::function<void(uint64_t*, int)>> callBacks;
    for (auto& process_function : processFunctions) {
        if (process_function == "ld_matrix") {
            Pheno pheno;
            Marker marker;
            Geno geno(&pheno, &marker);
            geno.init_keep();
            geno.AFA1.resize(marker.count_extract());
            geno.countMarkers.resize(marker.count_extract());
            geno.init_async_buffer();
            if (!geno.filterMAF()) {
                std::vector<std::function<void(uint64_t*, int)>> freqCallBacks;
                freqCallBacks.emplace_back(std::bind(&Geno::freq64, &geno, std::placeholders::_1, std::placeholders::_2));
                geno.loop_64block(marker.get_extract_index(), freqCallBacks);
                geno.resetLoop();
                geno.init_async_buffer();
            }

            LD ld(&geno);

            LOGGER.i(0, "Generating LD matrix...");
            uint32_t window = options_i["LD_window"] * 1000;
            uint32_t total_num_marker = marker.count_extract();
            uint32_t cur_index_marker = 0;
            callBacks.emplace_back(std::bind(&LD::readGeno, &ld, std::placeholders::_1, std::placeholders::_2));

            while (cur_index_marker < total_num_marker) {
                cur_buffer = !cur_buffer;
                bool isX;
                std::vector<uint32_t> indices1 = marker.getNextWindowIndex(cur_index_marker, window, chr_ends, isX);
                geno_buffer[cur_buffer].reset(new double[indices1.size() * num_indi]);
                cur_buffer_offset[cur_buffer] = 0;
                geno.num_finished_markers = cur_index_marker;
                geno.init_async_buffer();
                geno.loop_64block(indices1, callBacks, false);
                cur_index_marker += indices1.size();

                // if another buffer is NA,  not chr ends and still in range;
                if ((!geno_buffer[!cur_buffer]) && (!chr_ends)) {
                    continue;
                }
                ld.calcLD();
                LOGGER.p(0, fixedToString(cur_index_marker * 100.0 / total_num_marker, 2) + "% finished.");
            }
            // last block if not chr ends;
            if (geno_buffer[cur_buffer]) {
                ld.calcLD();
            }
        }
    }
}
