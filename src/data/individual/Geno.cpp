/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   New implementation: read and process genotype of plink format in block way.

   Depends on the class of marker and phenotype

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#define NOMINMAX
#include "data/individual/Geno.h"

#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"
#include "data/individual/formats/BgenVariant.h"

#include "infra/AsyncBuffer.hpp"
#include "infra/bit_ops.hpp"
#include "infra/file_utils.h"
#include "infra/Logger.h"
#include "infra/aligned_memory.h"
#include "infra/numeric_backend.h"
#include "infra/popcount.hpp"

#include <boost/algorithm/string.hpp>
#include "omp.h"
#include <pgenlib_ffi_support.h>
#include "third_party/Pgenlib/PgenReader.h"
#include "zlib.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

constexpr double MAF_EPSILON = 0.00000000000005684341886080801486968994140625; // 2^-44
constexpr int MAX_MOVE_MARKERS = 4;

#ifdef _WIN64
  #include <intrin.h>
uint32_t __inline ctz64u(uint64_t value) {
    unsigned long tz = 0;
    _BitScanForward64(&tz, value);
    return tz;
}
#else
  #if defined(__linux__) && GCTA_CPU_x86
__attribute__((target("default")))
  #endif
uint32_t ctz64u(uint64_t value) {
    return __builtin_ctzll(value);
}
  #if defined(__linux__) && GCTA_CPU_x86
__attribute__((target("bmi")))
uint32_t ctz64u(uint64_t value) {
    return __builtin_ctzll(value);
}
  #endif

#endif

#if defined(__linux__) && GCTA_CPU_x86
__attribute__((target("default")))
#endif
uint64_t fill_inter_zero(uint64_t value) {
    return infra::interleave_zeros32(static_cast<uint32_t>(value));
}
#if defined(__linux__) && GCTA_CPU_x86
#include <x86intrin.h>

__attribute__((target("bmi2")))
uint64_t fill_inter_zero(uint64_t value) {
    return _pdep_u64(value, 0x5555555555555555U);
}
#endif

using Halfword = uint32_t;
const uintptr_t k1_lu = (uintptr_t)1;

namespace {

#if defined(__linux__) && GCTA_CPU_x86
  #if defined(__has_attribute)
    #if __has_attribute(target_clones)
      #define GCTA_GENO_POPCNT_CLONES __attribute__((target_clones("default", "popcnt")))
    #endif
  #endif
#endif
#ifndef GCTA_GENO_POPCNT_CLONES
  #define GCTA_GENO_POPCNT_CLONES
#endif

constexpr uint64_t GENO_LOW_BIT_MASK = 6148914691236517205UL;

struct SexGenoCounts {
    uint32_t even_ct_ = 0;
    uint32_t odd_ct_ = 0;
    uint32_t both_ct_ = 0;
    uint32_t even_ct_m_ = 0;
    uint32_t odd_ct_m_ = 0;
    uint32_t both_ct_m_ = 0;
};

struct XFreqCounts {
    uint32_t even_ct_ = 0;
    uint32_t odd_ct_ = 0;
    uint32_t both_ct_ = 0;
    uint32_t odd_ct_m_ = 0;
    uint32_t both_ct_m_ = 0;
};

struct AutosomeFreqCounts {
    uint32_t even_ct_ = 0;
    uint32_t odd_ct_ = 0;
    uint32_t both_ct_ = 0;
};

GCTA_GENO_POPCNT_CLONES
SexGenoCounts count_sex_geno_words(const uint64_t* geno_words, const uint64_t* expanded_gender_mask,
                                   std::size_t word_count) {
    SexGenoCounts counts;
    for (std::size_t i = 0; i < word_count; i++) {
        const uint64_t mask_gender = expanded_gender_mask[i];
        const uint64_t geno_word = geno_words[i];
        const uint64_t geno_high = GENO_LOW_BIT_MASK & (geno_word >> 1);
        const uint64_t geno_low = geno_word & GENO_LOW_BIT_MASK;
        const uint64_t geno_both = geno_word & geno_high;
        counts.odd_ct_ += static_cast<uint32_t>(infra::popcount64(geno_low));
        counts.even_ct_ += static_cast<uint32_t>(infra::popcount64(geno_high));
        counts.both_ct_ += static_cast<uint32_t>(infra::popcount64(geno_both));
        counts.even_ct_m_ += static_cast<uint32_t>(infra::popcount64(geno_high & mask_gender));
        counts.odd_ct_m_ += static_cast<uint32_t>(infra::popcount64(geno_low & mask_gender));
        counts.both_ct_m_ += static_cast<uint32_t>(infra::popcount64(geno_both & mask_gender));
    }
    return counts;
}

GCTA_GENO_POPCNT_CLONES
XFreqCounts count_x_freq_words(const uint64_t* geno_words, const uint64_t* expanded_gender_mask,
                               std::size_t word_count) {
    XFreqCounts counts;
    for (std::size_t i = 0; i < word_count; i++) {
        const uint64_t mask_gender = expanded_gender_mask[i];
        const uint64_t geno_word = geno_words[i];
        const uint64_t geno_high = GENO_LOW_BIT_MASK & (geno_word >> 1);
        const uint64_t geno_low = geno_word & GENO_LOW_BIT_MASK;
        const uint64_t geno_both = geno_word & geno_high;
        counts.odd_ct_ += static_cast<uint32_t>(infra::popcount64(geno_low));
        counts.even_ct_ += static_cast<uint32_t>(infra::popcount64(geno_high));
        counts.both_ct_ += static_cast<uint32_t>(infra::popcount64(geno_both));
        counts.odd_ct_m_ += static_cast<uint32_t>(infra::popcount64(geno_low & mask_gender));
        counts.both_ct_m_ += static_cast<uint32_t>(infra::popcount64(geno_both & mask_gender));
    }
    return counts;
}

GCTA_GENO_POPCNT_CLONES
AutosomeFreqCounts count_autosome_freq_words(const uint64_t* geno_words, std::size_t word_count) {
    AutosomeFreqCounts counts;
    for (std::size_t i = 0; i < word_count; i++) {
        const uint64_t geno_word = geno_words[i];
        const uint64_t geno_high = GENO_LOW_BIT_MASK & (geno_word >> 1);
        counts.odd_ct_ += static_cast<uint32_t>(infra::popcount64(geno_word & GENO_LOW_BIT_MASK));
        counts.even_ct_ += static_cast<uint32_t>(infra::popcount64(geno_high));
        counts.both_ct_ += static_cast<uint32_t>(infra::popcount64(geno_word & geno_high));
    }
    return counts;
}

#undef GCTA_GENO_POPCNT_CLONES

// Pgenlib's VecW accesses require vector-width alignment: 32 bytes in AVX2
// builds. new uintptr_t[] only guarantees 16, so allocate the sample masks on
// a cache line.
void allocate_sample_mask(uintptr_t** mask, std::size_t alignment, std::size_t bytes) {
    const int ret = infra::aligned_alloc(reinterpret_cast<void**>(mask), alignment, bytes);
    if (ret) LOGGER.e(0, "can't allocate enough memory to read genotype.");
}

} // namespace

std::map<std::string, std::string> Geno::options_;
std::map<std::string, double> Geno::options_d_;
std::vector<std::string> Geno::process_functions_;

// Legacy adapter: convert the static registration state written by
// into typed Options, then run the ordinary constructor.
// The loader state always seeds dos_dc (-1.0) and hard_call_thresh (0.9),
// while min_maf/max_maf stay unset until given; every read below uses the
// same operator[] fallback the old constructor used, so the legacy values
// are unchanged either way.
Geno::Options Geno::state_options() {
    Options opts;
    if (options_.find("geno_file") != options_.end()) {
        opts.bed_file_ = options_["geno_file"];
    }
    if (options_.find("m_file") != options_.end()) {
        opts.multi_bed_file_ = options_["m_file"];
    }
    if (options_.find("pgen_file") != options_.end()) {
        opts.pgen_file_ = options_["pgen_file"];
    }
    if (options_.find("mpgen_file") != options_.end()) {
        opts.multi_pgen_file_ = options_["mpgen_file"];
    }
    if (options_.find("bgen_file") != options_.end()) {
        opts.bgen_file_ = options_["bgen_file"];
    }
    if (options_.find("mbgen_file") != options_.end()) {
        opts.multi_bgen_file_ = options_["mbgen_file"];
    }
    if (options_.find("update_freq_file") != options_.end()) {
        opts.update_freq_file_ = options_["update_freq_file"];
    }
    opts.out_ = options_["out"];
    opts.recode_method_ = options_["recode_method"];
    opts.min_maf_ = options_d_["min_maf"];
    opts.max_maf_ = options_d_["max_maf"];
    opts.geno_rate_ = options_d_["geno_rate"];
    opts.info_score_ = options_d_["info_score"];
    opts.dos_dc_ = options_d_["dos_dc"];
    opts.hard_call_thresh_ = options_d_["hard_call_thresh"];
    opts.dosage_call_ = options_.find("dosage_call") != options_.end();
    opts.sex_mode_ = options_.find("sex") != options_.end();
    return opts;
}

Geno::Geno(Pheno* initial_pheno, Marker* initial_marker) : Geno(initial_pheno, initial_marker, state_options()) {
}

Geno::Geno(Pheno* initial_pheno, Marker* initial_marker, const Options& options) : opts_(options) {
    geno_files_.clear();
    int num_geno = 0;
    if (!options.bed_file_.empty()) {
        geno_format_ = "BED";
        geno_files_.push_back(options.bed_file_);
        num_geno++;
        has_info_ = false;
    }

    if (!options.multi_bed_file_.empty()) {
        geno_format_ = "BED";
        boost::split(geno_files_, options.multi_bed_file_, boost::is_any_of("\t "));
        num_geno++;
        has_info_ = false;
    }

    if (!options.pgen_file_.empty()) {
        geno_format_ = "PGEN";
        geno_files_.push_back(options.pgen_file_);
        boost::split(geno_files_, options.pgen_file_, boost::is_any_of("\t "));
        num_geno++;
        has_info_ = false;
    }

    if (!options.multi_pgen_file_.empty()) {
        geno_format_ = "PGEN";
        boost::split(geno_files_, options.multi_pgen_file_, boost::is_any_of("\t "));
        num_geno++;
        has_info_ = false;
    }

    if (!options.bgen_file_.empty()) {
        geno_format_ = "BGEN";
        geno_files_.push_back(options.bgen_file_);
        num_geno++;
        has_info_ = true;
    }

    if (!options.multi_bgen_file_.empty()) {
        geno_format_ = "BGEN";
        boost::split(geno_files_, options.multi_bgen_file_, boost::is_any_of("\t "));
        num_geno++;
        has_info_ = true;
    }

    if (num_geno == 0) {
        LOGGER.e(0, "no genotype file is specified");
    }

    // open and check genotype files
    open_g_files();

    this->pheno_ = initial_pheno;
    this->marker_ = initial_marker;

    // register format handlers subset manner
    pre_geno_double_funcs_["BED"] = &Geno::pre_geno_double_bed;
    pre_geno_double_funcs_["PGEN"] = &Geno::pre_geno_double_pgen;
    pre_geno_double_funcs_["BGEN"] = &Geno::pre_geno_double_bgen;

    get_geno_double_funcs_["BED"] = &Geno::get_geno_double_bed;
    get_geno_double_funcs_["PGEN"] = &Geno::get_geno_double_pgen;
    get_geno_double_funcs_["BGEN"] = &Geno::get_geno_double_bgen;

    end_geno_double_funcs_["BED"] = &Geno::end_geno_double_bed;
    end_geno_double_funcs_["PGEN"] = &Geno::end_geno_double_pgen;
    end_geno_double_funcs_["BGEN"] = &Geno::end_geno_double_bgen;

    read_geno_funcs_["BED"] = &Geno::read_geno_bed;
    read_geno_funcs_["PGEN"] = &Geno::read_geno_pgen;
    read_geno_funcs_["BGEN"] = &Geno::read_geno_bgen;

    // BED legacy codes
    num_raw_sample_ = initial_pheno->count_raw();
    num_byte_per_marker_ = (num_raw_sample_ + 3) / 4;
    num_byte_buffer_ = num_byte_per_marker_ * Geno::MARKERS_PER_BLOCK;

    set_maf(options.min_maf_);
    set_max_maf(options.max_maf_);
    set_filter_info(options.info_score_);
    set_filter_miss(1.0 - options.geno_rate_);

    std::string filterprompt = "Threshold to filter variants:";
    bool out_filter_prompt = false;
    if (options.min_maf_ != 0.0) {
        filterprompt += " MAF > " + std::to_string(options.min_maf_);
        out_filter_prompt = true;
    }
    if (options.max_maf_ != 0.5) {
        filterprompt += std::string(out_filter_prompt ? "," : "") + " MAF < " + std::to_string(options.max_maf_);
        out_filter_prompt = true;
    }
    if (options.info_score_ != 0.0) {
        filterprompt += std::string(out_filter_prompt ? "," : "") + " imputation INFO score > " + std::to_string(options.info_score_);
        out_filter_prompt = true;
    }

    if (options.geno_rate_ != 1.0) {
        filterprompt += std::string(out_filter_prompt ? "," : "") + " missingness rate < " + std::to_string(options.geno_rate_);
        out_filter_prompt = true;
    }
    if (out_filter_prompt) {
        LOGGER << filterprompt << "." << std::endl;
    }
    if (options.dos_dc_ == 1.0) {
        i_grm_dc_ = 1;
        i_dc_ = 1;
        LOGGER << "Switch to the full dosage compensation mode." << std::endl;
    } else if (options.dos_dc_ == 0.0) {
        i_grm_dc_ = 0;
        i_dc_ = 0;
        LOGGER << "Switch to the no dosage compensation mode." << std::endl;
    } else {
        // default equal variance mode for grm
        i_grm_dc_ = -1;
        // compensation mode for x
        i_dc_ = 1;
    }

    init_af(options.update_freq_file_);
}

Geno::~Geno() {
    close_g_files();
    if (async_buffer_) delete async_buffer_;
    if (keep_mask_) delete[] keep_mask_;
    if (keep_male_mask_) delete[] keep_male_mask_;
}

void Geno::init_keep() {
    num_keep_sample_ = pheno_->count_keep();
    total_markers_ = 2 * num_keep_sample_;
    num_byte_keep_geno1_ = (num_keep_sample_ + 3) / 4;
    num_item_1geno_ = (num_keep_sample_ + 31) / 32;
    num_item_geno_buffer_ = num_item_1geno_ * Geno::MARKERS_PER_BLOCK;

    if (keep_mask_) delete[] keep_mask_;
    keep_mask_ = new uint64_t[(num_raw_sample_ + 63) / 64]();
    pheno_->get_mask_bit(keep_mask_);

    is_x_ = false;
    if (keep_male_mask_) delete[] keep_male_mask_;
    if (opts_.sex_mode_) {
        is_x_ = true;
        num_male_keep_sample_ = pheno_->count_male();
        total_markers_ -= pheno_->count_male();
        keep_male_mask_ = new uint64_t[(num_keep_sample_ + 63) / 64]();
        for (auto male_index : pheno_->get_male_extract_index()) {
            keep_male_mask_[male_index / 64] |= 1ULL << (male_index % 64);
        }
    }
}

//
// true:  filtered; flase: not neccesory to filter
bool Geno::filter_maf() {
    if ((opts_.min_maf_ != 0.0) || (opts_.max_maf_ != 0.5)) {
        LOGGER.i(0, "Computing allele frequencies...");
        std::vector<std::function<void(uint64_t*, int)>> call_backs;
        call_backs.emplace_back(std::bind(&Geno::freq64, this, std::placeholders::_1, std::placeholders::_2));
        loop_64block(this->marker_->get_extract_index(), call_backs);
        // We adopt the EPSILON from plink, because the double value may have some precision issue;
        double maf_min_threshold = opts_.min_maf_ * (1.0 - MAF_EPSILON);
        double maf_max_threshold = opts_.max_maf_ * (1.0 + MAF_EPSILON);
        std::vector<uint32_t> extract_index;
        double current_allele_frequency;
        const int num_allele_frequencies = static_cast<int>(a1_freq_.size());

        for (int index = 0; index != num_allele_frequencies; index++) {
            current_allele_frequency = a1_freq_[index];
            if (current_allele_frequency > 0.5) current_allele_frequency = 1.0 - current_allele_frequency;
            if ((current_allele_frequency > maf_min_threshold) && (current_allele_frequency < maf_max_threshold)) {
                extract_index.push_back(index);
            }
        }

        std::vector<double> a1_freq_bak = a1_freq_;
        std::vector<uint32_t> count_markerso = count_markers_;

        a1_freq_.resize(extract_index.size());
        count_markers_.resize(extract_index.size());

        #pragma omp parallel for
        for (uint32_t index = 0; index < extract_index.size(); index++) {
            uint32_t cur_index = extract_index[index];
            a1_freq_[index] = a1_freq_bak[cur_index];
            count_markers_[index] = count_markerso[cur_index];
        }

        marker_->keep_extracted_index(extract_index);

        LOGGER.i(0, std::to_string(extract_index.size()) + " SNPs remain from --maf or --max-maf,  ");
        num_marker_freq_ = extract_index.size();
        b_freq_filtered_ = true;
        num_finished_markers_ = 0;
        return true;
    } else {
        return false;
    }
}

void Geno::init_af(std::string allele_file_name) {
    a1_freq_.clear();
    count_markers_.clear();
    if (!allele_file_name.empty()) {
        LOGGER.i(0, "Reading frequencies from [" + allele_file_name + "]...");
        // The frequency is the last column, so both the documented three-column
        // file and a file with an extra allele column are read correctly.
        std::vector<int> field_return = {-1};
        std::vector<std::string> fields;
        std::vector<bool> a_rev;
        marker_->match_snp_list_file(allele_file_name, 3, field_return, fields, a_rev, false);

        a1_freq_.resize(a_rev.size());
        std::vector<uint32_t> extract_index;
        bool filter_by_maf = false;
        const int num_reversed_alleles = static_cast<int>(a_rev.size());
        for (int i = 0; i < num_reversed_alleles; i++) {
            double af;
            try {
                af = stod(fields[i]);
            } catch (std::out_of_range&) {
                LOGGER.e(0, "the third column should be numeric");
            }
            if (af < 0 || af > 1.0) {
                LOGGER.e(0, "frequency values should range from 0 to 1");
            }
            double maf = std::min(af, 1.0 - af);
            if (maf > min_maf_ && maf < max_maf_) {
                extract_index.push_back(i);
            } else {
                filter_by_maf = true;
            }

            if (a_rev[i]) {
                a1_freq_[i] = 1.0 - af;
            } else {
                a1_freq_[i] = af;
            }
        }
        LOGGER.i(0, "Frequencies of " + std::to_string(a1_freq_.size()) + " SNPs are updated.");

        marker_->keep_extracted_index(extract_index);
        std::vector<double> a1_freq_bak = a1_freq_;

        a1_freq_.resize(extract_index.size());
        count_markers_.resize(extract_index.size());

        #pragma omp parallel for
        for (uint32_t index = 0; index < extract_index.size(); index++) {
            uint32_t cur_index = extract_index[index];
            a1_freq_[index] = a1_freq_bak[cur_index];
        }
        if (filter_by_maf) LOGGER << "  " << extract_index.size() << " SNPs remain after MAF filtering." << std::endl;
        b_has_pre_af_ = true;
    }
}

void Geno::init_async_buffer() {
    if (async_buffer_) {
        delete async_buffer_;
    }
    async_buffer_ = new AsyncBuffer<uint8_t>(num_byte_buffer_);
    if (!async_buffer_->init_status()) {
        LOGGER.e(0, "can't allocate enough memory to read genotype.");
    }
}

void Geno::read_bed(const std::vector<uint32_t>& raw_marker_index) {

    // init start index for each file
    std::vector<int32_t> pos;
    pos.push_back(-1);
    const int num_geno_files = static_cast<int>(geno_files_.size());
    for (int i = 0; i != num_geno_files - 1; i++) {
        pos.push_back(marker_->count_raw(i) - 1);
    }

    // init files handles;
    std::vector<FILE*> p_files;
    for (auto& cur_bed_file : geno_files_) {
        FILE* p_file = fopen(cur_bed_file.c_str(), "rb");
        if (p_file == nullptr) {
            LOGGER.e(0, "can't open [" + cur_bed_file + "] to read.");
        }

        fseek(p_file, 3, SEEK_SET);
        p_files.push_back(p_file);
    }

    uint8_t* write_buffer = nullptr;
    int num_marker_read = 0;
    bool b_new_write = true;
    const std::size_t num_bytes_per_marker = static_cast<std::size_t>(num_byte_per_marker_);
    for (auto& cur_marker_index : raw_marker_index) {
        if (b_new_write) {
            write_buffer = async_buffer_->start_write();
            b_new_write = false;
        }
        int cur_file_index = marker_->get_m_index(cur_marker_index);
        FILE* p_file = p_files[cur_file_index];
        int32_t lag_index = cur_marker_index - pos[cur_file_index];
        // very arbitary number to skip
        if (lag_index > 10) {
            fseek(p_file, ((uint64_t)lag_index - 1) * num_byte_per_marker_, SEEK_CUR);
        } else {
            for (int32_t ab_index = 1; ab_index < lag_index; ab_index++) {
                if (fread(write_buffer, 1, num_bytes_per_marker, p_file) != num_bytes_per_marker) {
                    LOGGER.e(0, "error in reading data from [" + geno_files_[cur_file_index] + "].\nThere might be some problems with your storage, or have you changed the files?");
                }
            }
        }

        size_t read_count = fread(write_buffer, 1, num_bytes_per_marker, p_file);
        if (read_count != num_bytes_per_marker) {
            LOGGER.e(0, "error in reading data from [" + geno_files_[cur_file_index] + "].\nThere might be some problems with your storage, or the files have been changed?");
        }
        write_buffer += num_byte_per_marker_;
        pos[cur_file_index] = cur_marker_index;

        num_marker_read += 1;
        if (num_marker_read == Geno::MARKERS_PER_BLOCK) {
            async_buffer_->end_write();
            b_new_write = true;
            num_marker_read = 0;
        }
    }

    if (!b_new_write) {
        async_buffer_->end_write();
    }

    for (auto& p_file : p_files) {
        fclose(p_file);
    }
}

void Geno::pre_geno_double(int num_marker_buf, bool new_make_geno, bool new_geno_center, bool new_geno_std, bool new_make_miss) {
    sample_keep_index_ = pheno_->get_index_keep();
    keep_sample_ct_ = sample_keep_index_.size();
    raw_sample_ct_ = pheno_->count_raw();
    num_marker_block_ = num_marker_buf;
    // sex mode
    keep_sex_index_ = pheno_->get_sex_valid_raw_index();
    keep_male_index_ = pheno_->get_male_raw_index();
    keep_male_extract_index_ = pheno_->get_male_extract_index();
    keep_male_sample_ct_ = keep_male_index_.size();

    this->b_make_geno_ = new_make_geno;
    this->b_geno_center_ = new_geno_center;
    this->b_geno_std_ = new_geno_std;
    this->b_make_miss_ = new_make_miss;

    num_markers_read_blocks_.resize(3);
    is_markers_sex_xys_.resize(3);
    file_index_buf_.resize(3);

    (this->*pre_geno_double_funcs_[geno_format_])();

    // init base SNP each file for read
    base_index_lookup_.clear();
    base_index_lookup_.push_back(0);
    int32_t sum_index = 0;
    for (std::size_t i = 0; i < geno_files_.size() - 1; i++) {
        sum_index += raw_count_snps_[i];
        base_index_lookup_.push_back(sum_index);
    }

    miss_ptr_size_ = PgenReader::GetSubsetMaskSize(keep_sample_ct_);
}

void Geno::pre_geno_double_pgen() {
    has_info_ = false;
    compress_formats_.clear();
    raw_count_samples_.clear();
    raw_count_snps_.clear();

    const int num_geno_files = static_cast<int>(geno_files_.size());
    for (int i = 0; i < num_geno_files; i++) {
        MarkerParam cur_param = marker_->get_marker_params(i);
        compress_formats_.push_back(cur_param.compress_format_);
        raw_count_samples_.push_back(raw_sample_ct_);
        raw_count_snps_.push_back(cur_param.raw_count_snp_);
    }

    // raw genotype buffer size, alligned
    pgen_geno_ptr_size_ = (PgenReader::GetGenoBufPtrSize(keep_sample_ct_) + 63) / 64 * 64;
    pgen_dosage_main_ptr_size_ = (PgenReader::GetDosageMainSize(keep_sample_ct_) + 63) / 64 * 64;
    pgen_dosage_present_ptr_size_ = (PgenReader::GetDosagePresentSize(keep_sample_ct_) + 63) / 64 * 64;

    pgen_geno_buf1_ptr_size_ = (pgen_geno_ptr_size_ + pgen_dosage_main_ptr_size_ + pgen_dosage_present_ptr_size_ + 1 + 63) / 64 * 64;
    async_buf64_ = new AsyncBuffer<uintptr_t>(pgen_geno_buf1_ptr_size_ * num_marker_block_);
    if (!async_buf64_->init_status()) {
        LOGGER.e(0, "can't allocate enough memory to read genotype.");
    }
}

void Geno::pre_geno_double_bed() {
    has_info_ = false;
    // checking the bed files

    compress_formats_.clear();
    raw_count_samples_.clear();
    raw_count_snps_.clear();

    const int num_geno_files = static_cast<int>(geno_files_.size());
    for (int i = 0; i < num_geno_files; i++) {
        MarkerParam cur_param = marker_->get_marker_params(i);
        compress_formats_.push_back(cur_param.compress_format_);
        raw_count_samples_.push_back(raw_sample_ct_);
        raw_count_snps_.push_back(cur_param.raw_count_snp_);
    }

    // raw genotype buffer size
    uint32_t raw_sample_ct = raw_sample_ct_;
    bed_raw_geno_buf1_ptr_size_ = PgenReader::GetGenoBufPtrSize(raw_sample_ct);
    async_buf64_ = new AsyncBuffer<uintptr_t>(bed_raw_geno_buf1_ptr_size_ * num_marker_block_);
    if (!async_buf64_->init_status()) {
        LOGGER.e(0, "can't allocate enough memory to read genotype.");
    }

    mask_ptr_size_ = PgenReader::GetSubsetMaskSize(raw_sample_ct);
    const std::size_t mask_bytes = static_cast<std::size_t>(mask_ptr_size_) * sizeof(uintptr_t);
    const std::size_t mask_alignment = infra::cache_line_size();

    allocate_sample_mask(&keep_mask_ptr_, mask_alignment, mask_bytes);
    allocate_sample_mask(&keep_mask_inter_ptr_, mask_alignment, mask_bytes);
    PgenReader::SetSampleSubsets(sample_keep_index_, raw_sample_ct, keep_mask_ptr_, keep_mask_inter_ptr_);

    allocate_sample_mask(&sex_mask_ptr_, mask_alignment, mask_bytes);
    allocate_sample_mask(&sex_mask_inter_ptr_, mask_alignment, mask_bytes);
    PgenReader::SetSampleSubsets(keep_sex_index_, raw_sample_ct, sex_mask_ptr_, sex_mask_inter_ptr_);

    allocate_sample_mask(&male_mask_ptr_, mask_alignment, mask_bytes);
    allocate_sample_mask(&male_mask_inter_ptr_, mask_alignment, mask_bytes);
    PgenReader::SetSampleSubsets(keep_male_index_, raw_sample_ct, male_mask_ptr_, male_mask_inter_ptr_);

    // for missing pointer size of 1 genotype
}

void Geno::pre_geno_double_bgen() {
    has_info_ = true;

    compress_formats_.clear();
    raw_count_samples_.clear();
    raw_count_snps_.clear();
    const int num_geno_files = static_cast<int>(geno_files_.size());
    for (int i = 0; i < num_geno_files; i++) {
        MarkerParam cur_param = marker_->get_marker_params(i);
        if (cur_param.raw_count_sample_ != pheno_->count_raw()) {
            LOGGER.e(0, "inconsistent sample sizes between the .bgen file [" + geno_files_[i] + "] and the .sample file (specified by --sample).");
        }
        compress_formats_.push_back(cur_param.compress_format_);
        raw_count_samples_.push_back(cur_param.raw_count_sample_);
        raw_count_snps_.push_back(cur_param.raw_count_snp_);
    }

    bgen_raw_geno_buf1_ptr_size_ = marker_->get_max_geno_marker_uptr_size();
    async_buf64_ = new AsyncBuffer<uintptr_t>(bgen_raw_geno_buf1_ptr_size_ * num_marker_block_);
    if (!async_buf64_->init_status()) {
        LOGGER.e(0, "can't allocate enough memory to read genotype.");
    }
}

int next_buf_index(int cur_index) {
    return (cur_index + 1) % 3;
}

void Geno::read_geno(const std::vector<uint32_t>& extract_index) {
    (this->*read_geno_funcs_[geno_format_])(extract_index);
}

void Geno::read_geno_bed(const std::vector<uint32_t>& extract_index) {
    const std::vector<uint32_t> raw_marker_index = marker_->get_extract_index();
    std::vector<uint32_t> raw_indices(extract_index.size());
    std::transform(extract_index.begin(), extract_index.end(), raw_indices.begin(),
                   [&raw_marker_index](size_t pos) { return raw_marker_index[pos]; });

    uintptr_t* g_buf = nullptr;
    uint32_t num_marker = extract_index.size();
    uint32_t finished_marker = 0;
    uint32_t next_size;
    int pre_file_index = -1;
    int file_index = 0;
    int base_index = base_index_lookup_[file_index];
    PgenReader reader;
    bool chr_ends;
    uint8_t is_sex_xy;
    int cur_write_buf_index = 0;
    while (finished_marker != num_marker && (next_size = marker_->get_next_size(raw_indices, finished_marker, num_marker_block_, file_index, chr_ends, is_sex_xy)) != 0) {
        g_buf = async_buf64_->start_write();
        const int num_next = static_cast<int>(next_size);
        for (int i = 0; i < num_next; i++) {
            int process_index = finished_marker + i;
            int raw_index = raw_indices[process_index];
            int cur_extract_index = extract_index[process_index];
            if (pre_file_index != file_index) {
                reader.Load(geno_files_[file_index], &raw_count_samples_[file_index], &raw_count_snps_[file_index], sample_keep_index_);
                base_index = base_index_lookup_[file_index];
                pre_file_index = file_index;
            }
            int lag_index = raw_index - base_index;
            reader.ReadRawFullHard(g_buf, lag_index);

            g_buf += bed_raw_geno_buf1_ptr_size_;
        }

        finished_marker += next_size;
        num_markers_read_blocks_[cur_write_buf_index] = next_size;
        is_markers_sex_xys_[cur_write_buf_index] = is_sex_xy;
        file_index_buf_[cur_write_buf_index] = file_index;
        async_buf64_->end_write();
        cur_write_buf_index = next_buf_index(cur_write_buf_index);
    }
}

void Geno::read_geno_pgen(const std::vector<uint32_t>& extract_index) {
    const std::vector<uint32_t> raw_marker_index = marker_->get_extract_index();
    std::vector<uint32_t> raw_indices(extract_index.size());
    std::transform(extract_index.begin(), extract_index.end(), raw_indices.begin(),
                   [&raw_marker_index](size_t pos) { return raw_marker_index[pos]; });

    uintptr_t* g_buf = nullptr;
    uint32_t num_marker = extract_index.size();
    uint32_t finished_marker = 0;
    uint32_t next_size;
    int pre_file_index = -1;
    int file_index = 0;
    int base_index = base_index_lookup_[file_index];
    PgenReader reader;
    bool chr_ends;
    uint8_t is_sex_xy;
    int cur_write_buf_index = 0;
    while ((finished_marker != num_marker) && (next_size = marker_->get_next_size(raw_indices, finished_marker, num_marker_block_, file_index, chr_ends, is_sex_xy)) != 0) {
        g_buf = async_buf64_->start_write();
        const int num_next = static_cast<int>(next_size);
        for (int i = 0; i < num_next; i++) {
            int process_index = finished_marker + i;
            int raw_index = raw_indices[process_index];
            int cur_extract_index = extract_index[process_index];
            if (pre_file_index != file_index) {
                reader.Load(geno_files_[file_index], &raw_count_samples_[file_index], &raw_count_snps_[file_index], sample_keep_index_);
                base_index = base_index_lookup_[file_index];
                pre_file_index = file_index;
            }
            int lag_index = raw_index - base_index;
            int al_idx = marker_->is_effec_rev_raw(raw_index) ? 0 : 1;
            // Hard-call variants leave the trailing dosage-count word unset.
            g_buf[pgen_geno_buf1_ptr_size_ - 1] = 0;
            reader.ReadDosage(g_buf, lag_index, al_idx);
            g_buf += pgen_geno_buf1_ptr_size_;
        }

        finished_marker += next_size;
        num_markers_read_blocks_[cur_write_buf_index] = next_size;
        is_markers_sex_xys_[cur_write_buf_index] = is_sex_xy;
        file_index_buf_[cur_write_buf_index] = file_index;
        async_buf64_->end_write();
        cur_write_buf_index = next_buf_index(cur_write_buf_index);
    }
}

void Geno::get_geno_double(uintptr_t* genobuf, int buf_index, GenoBufItem* gbuf) {
    (this->*get_geno_double_funcs_[geno_format_])(genobuf, buf_index, gbuf);
}

void Geno::get_geno_double_pgen(uintptr_t* genobuf, int idx, GenoBufItem* gbuf) {
    uintptr_t* cur_buf = genobuf + idx * pgen_geno_buf1_ptr_size_;
    uintptr_t* dosage_present = cur_buf + pgen_geno_ptr_size_;
    uint16_t* dosage_main = reinterpret_cast<uint16_t*>(cur_buf + pgen_geno_ptr_size_ + pgen_dosage_present_ptr_size_);
    uint32_t dosage_ct = cur_buf[pgen_geno_buf1_ptr_size_ - 1];
    uint8_t is_sex_xy = is_markers_sex_xys_[cur_buffer_index_];
    if (dosage_ct != 0 && dosage_ct != keep_sample_ct_) {
        LOGGER.e(0, "GCTA can't support mix hard-call and dosage currently.");
    }

    static thread_local std::vector<double> raw_geno;
    raw_geno.resize(keep_sample_ct_);
    plink2::Dosage16ToDoublesMinus9(cur_buf, dosage_present, dosage_main, keep_sample_ct_, dosage_ct, raw_geno.data());

    static thread_local std::vector<bool> male_mask;
    if (is_sex_xy == 1) {
        male_mask.assign(keep_sample_ct_, false);
        for (auto index : keep_male_extract_index_) male_mask[index] = true;
    }

    uint32_t valid_n = 0;
    double dosage = 0.0;
    double dosage_sq = 0.0;
    double male_dosage = 0.0;
    uint32_t male_valid_n = 0;
    uint32_t male_het_n = 0;
    uint32_t male_hom_alt_n = 0;
    uint32_t hom_alt_n = 0;
    for (uint32_t i = 0; i < keep_sample_ct_; i++) {
        if (raw_geno[i] == -9.0) continue;
        double value = raw_geno[i];
        valid_n++;
        dosage += value;
        dosage_sq += value * value;
        if (value == 2.0) hom_alt_n++;
        if (is_sex_xy == 1 && male_mask[i]) {
            male_valid_n++;
            male_dosage += value;
            if (value == 1.0) male_het_n++;
            if (value == 2.0) male_hom_alt_n++;
        }
    }
    gbuf->valid_ = false;
    if (valid_n == 0) return;

    double af;
    double mean;
    uint32_t valid_allele;
    if (is_sex_xy == 1) {
        double dosage_half = dosage - male_dosage - 0.5 * male_het_n;
        // Male hom-alt contributes one A1 allele, unlike the two counted by dosage.
        double allele_dosage = dosage - male_hom_alt_n - 0.5 * male_het_n;
        valid_allele = 2 * valid_n - male_valid_n;
        af = allele_dosage / valid_allele;
        mean = (i_dc_ == 1) ? dosage / valid_n : dosage_half / valid_n;
    } else {
        valid_allele = 2 * valid_n;
        af = dosage / valid_allele;
        mean = 2.0 * af;
    }
    double sample_variance = 0.0;
    if (valid_n > 1) {
        if (is_sex_xy == 1 && i_dc_ != 1) {
            double dosage_half = dosage - male_dosage - 0.5 * male_het_n;
            sample_variance = (dosage + 2.0 * hom_alt_n - 0.75 * male_het_n - 3.0 * hom_alt_n - dosage_half * mean) / (valid_n - 1.0);
        } else {
            sample_variance = (dosage_sq - valid_n * mean * mean) / (valid_n - 1.0);
        }
    }
    if (b_has_pre_af_) {
        af = a1_freq_[gbuf->extracted_marker_index_];
        mean = 2.0 * af;
    }
    if (is_sex_xy == 1 && b_grm_) {
        mean = 2.0 * af;
    }

    double maf = std::min(af, 1.0 - af);
    if (maf < min_maf_ || maf > max_maf_ || 1.0 * valid_n / keep_sample_ct_ < d_filter_miss_) return;
    gbuf->valid_ = true;
    gbuf->af_ = af;
    gbuf->n_valid_n_ = valid_n;
    gbuf->n_valid_allele_ = valid_allele;
    gbuf->mean_ = mean;
    gbuf->sd_ = f_std_ ? sample_variance : mean * (1.0 - af);
    if (b_has_pre_af_) gbuf->sd_ = 2.0 * af * (1.0 - af);

    if (b_make_miss_) gbuf->missing_.assign(miss_ptr_size_, 0);
    if (!b_make_geno_) return;

    double sd = gbuf->sd_;
    if (sd < 1.0e-50) {
        gbuf->valid_ = false;
        return;
    }
    double center_value = b_geno_center_ ? mean : 0.0;
    double missing_value = (mean - center_value);
    double rdev = 1.0;
    if (b_grm_dom_) {
        double psq = 0.5 * mean * mean;
        if (b_geno_center_) center_value = psq;
        missing_value = psq - center_value;
        if (b_geno_std_) rdev = 1.0 / sd;
    } else if (b_geno_std_) {
        rdev = sqrt(1.0 / sd);
    }

    gbuf->geno_.resize(keep_sample_ct_);
    for (uint32_t i = 0; i < keep_sample_ct_; i++) {
        if (raw_geno[i] == -9.0) {
            gbuf->geno_[i] = missing_value;
            if (b_make_miss_) gbuf->missing_[i / 64] |= (1UL << (i % 64));
        } else {
            gbuf->geno_[i] = (raw_geno[i] - center_value) * rdev;
        }
    }

    if (is_sex_xy == 1) {
        double weight;
        bool need_weight;
        set_male_weight(weight, need_weight);
        if (need_weight) {
            if (b_grm_) {
                for (std::size_t i = 0; i < keep_male_sample_ct_; i++) {
                    gbuf->geno_[keep_male_extract_index_[i]] *= weight;
                }
            } else {
                double correct_weight = (weight - 1) * rdev * center_value;
                for (std::size_t i = 0; i < keep_male_sample_ct_; i++) {
                    uint32_t cur_index = keep_male_extract_index_[i];
                    gbuf->geno_[cur_index] *= weight;
                    gbuf->geno_[cur_index] += correct_weight;
                }
            }
        }
    }
}

void Geno::get_geno_double_bed(uintptr_t* genobuf, int idx, GenoBufItem* gbuf) {
    SNPInfo snpinfo;
    uintptr_t* cur_buf = genobuf + idx * bed_raw_geno_buf1_ptr_size_;
    uint8_t is_sex_xy = is_markers_sex_xys_[cur_buffer_index_];
    if (is_sex_xy != 1) {
        PgenReader::CountHardFreqMissExt(cur_buf, keep_mask_inter_ptr_, raw_sample_ct_, keep_sample_ct_, &snpinfo, f_std_);
    } else {
        std::string errmsg;
        PgenReader::CountHardFreqMissExtX(cur_buf, keep_mask_inter_ptr_, male_mask_inter_ptr_, raw_sample_ct_, keep_sample_ct_, keep_male_sample_ct_, &snpinfo, errmsg, i_dc_ == 1, f_std_);
    }
    uint32_t cur_extract_index = gbuf->extracted_marker_index_;
    bool is_eff_rev = marker_->is_effec_rev(cur_extract_index);
    double af = is_eff_rev ? (1.0 - snpinfo.af) : snpinfo.af;
    if (b_has_pre_af_) {
        af = a1_freq_[cur_extract_index];
        snpinfo.mean = 2 * af;
        snpinfo.std = 2 * af * (1.0 - af);
    }
    double maf = std::min(af, 1.0 - af);
    if (maf >= min_maf_ && maf <= max_maf_) {
        if (snpinfo.nMissRate >= d_filter_miss_) {
            gbuf->valid_ = true;
            gbuf->af_ = af;
            gbuf->n_valid_n_ = snpinfo.N;
            gbuf->n_valid_allele_ = snpinfo.AlCount;

            if (b_grm_) {
                gbuf->mean_ = 2.0 * af;
            } else {
                gbuf->mean_ = snpinfo.mean;
            }
            if (f_std_) {
                gbuf->sd_ = snpinfo.std;
            } else {
                gbuf->sd_ = gbuf->mean_ * (1.0 - af);
            }
            if (b_make_geno_) {
                double mu = gbuf->mean_;
                double sd = gbuf->sd_;
                if (sd < 1.0e-50) {
                    gbuf->valid_ = false;
                    return;
                }

                double center_value = 0.0;
                double rdev = 1.0;
                double a0, a1, a2, na;

                if (!b_grm_dom_) {
                    if (b_geno_center_) {
                        center_value = mu;
                    }
                    if (b_geno_std_) {
                        rdev = sqrt(1.0 / sd);
                    }
                    double aa0 = 0.0, aa2 = 2.0;
                    if (is_eff_rev) {
                        double swap_value = aa0;
                        aa0 = aa2;
                        aa2 = swap_value;
                    }

                    a0 = (aa0 - center_value) * rdev;
                    a1 = (1.0 - center_value) * rdev;
                    a2 = (aa2 - center_value) * rdev;
                    na = (mu - center_value) * rdev;
                } else {
                    double psq = 0.5 * mu * mu;
                    if (b_geno_center_) center_value = psq; // psq
                    if (b_geno_std_) {
                        rdev = 1.0 / sd;
                    }
                    double aa0 = 0.0, aa2 = 2.0 * mu - 2.0;
                    if (is_eff_rev) {
                        double swap_value = aa0;
                        aa0 = aa2;
                        aa2 = swap_value;
                    }
                    a0 = (aa0 - center_value) * rdev;
                    a1 = (mu - center_value) * rdev;
                    a2 = (aa2 - center_value) * rdev;
                    na = (psq - center_value) * rdev;
                }

                const double lookup[32] __attribute__((aligned(16))) = GET_TABLE16(a0, a1, a2, na);
                gbuf->geno_.resize(keep_sample_ct_);
                uintptr_t* pmiss = nullptr;
                if (b_make_miss_) {
                    gbuf->missing_.resize(miss_ptr_size_);
                    pmiss = gbuf->missing_.data();
                }
                PgenReader::ExtractDoubleExt(cur_buf, keep_mask_ptr_, raw_sample_ct_, keep_sample_ct_, lookup, gbuf->geno_.data(), pmiss);
                // adjust for chr X;
                if (is_sex_xy == 1) {
                    double weight;
                    bool need_weight;
                    set_male_weight(weight, need_weight);
                    if (need_weight) {
                        if (b_grm_) {
                            for (std::size_t i = 0; i < keep_male_sample_ct_; i++) {
                                gbuf->geno_[keep_male_extract_index_[i]] *= weight;
                            }
                        } else {
                            double correct_weight = (weight - 1) * rdev * center_value;
                            for (std::size_t i = 0; i < keep_male_sample_ct_; i++) {
                                uint32_t cur_index = keep_male_extract_index_[i];
                                gbuf->geno_[cur_index] *= weight;
                                gbuf->geno_[cur_index] += correct_weight;
                            }
                        }
                    }
                }
            }
            return;
        }
    }
    gbuf->valid_ = false;
}

void Geno::read_geno_bgen(const std::vector<uint32_t>& extract_index) {
    const std::vector<uint32_t> raw_marker_index = marker_->get_extract_index();
    std::vector<uint32_t> raw_indices(extract_index.size());
    std::transform(extract_index.begin(), extract_index.end(), raw_indices.begin(),
                   [&raw_marker_index](size_t pos) { return raw_marker_index[pos]; });

    open_g_files();

    uintptr_t* g_buf = nullptr;
    uint32_t num_marker = extract_index.size();
    uint32_t finished_marker = 0;
    uint32_t next_size;
    int file_index = 0;
    bool chr_ends;
    uint8_t is_sex_xy;
    int cur_write_buf_index = 0;
    while (finished_marker != num_marker && (next_size = marker_->get_next_size(raw_indices, finished_marker, num_marker_block_, file_index, chr_ends, is_sex_xy)) != 0) {
        g_buf = async_buf64_->start_write();
        FILE* bgen_file = g_files_[file_index];
        const int num_next = static_cast<int>(next_size);
        for (int i = 0; i < num_next; i++) {
            int process_index = finished_marker + i;
            int raw_index = raw_indices[process_index];

            uint64_t pos, size;
            marker_->get_start_pos_size(raw_index, pos, size);
            fseek(bgen_file, pos, SEEK_SET);
            if (fread(g_buf, sizeof(char), size, bgen_file) != size) {
                int lag_index = raw_index - base_index_lookup_[file_index];
                LOGGER.e(0, "can't read " + std::to_string(lag_index) + "th SNP in [" + geno_files_[file_index] + "].");
            }
            g_buf += bgen_raw_geno_buf1_ptr_size_;
        }

        finished_marker += next_size;
        num_markers_read_blocks_[cur_write_buf_index] = next_size;
        is_markers_sex_xys_[cur_write_buf_index] = is_sex_xy;
        file_index_buf_[cur_write_buf_index] = file_index;
        async_buf64_->end_write();
        cur_write_buf_index = next_buf_index(cur_write_buf_index);
    }
}

void Geno::set_male_weight(double& weight, bool& need_weight) const {
    weight = 1.0;
    if (b_grm_) { // GRM
        weight = sqrt(0.5);
        if (i_grm_dc_ == 1) {
            weight *= sqrt(2.0);
        } else if (i_grm_dc_ == 0) {
            weight *= sqrt(0.5);
        }
    } else {
        if (i_dc_ == 0) {
            weight = 0.5;
        }
    }
    if (std::abs(weight - 1.0) > 1e-6) {
        need_weight = true;
    } else {
        need_weight = false;
    }
}

void Geno::get_geno_double_bgen(uintptr_t* genobuf, int idx, GenoBufItem* gbuf) {
    uintptr_t* cur_buf = genobuf + idx * bgen_raw_geno_buf1_ptr_size_;
    int file_index = file_index_buf_[cur_buffer_index_];
    std::string error_promp = std::to_string(gbuf->extracted_marker_index_) + "th SNP of [" + geno_files_[file_index] + "].";
    BgenVariant variant(
        compress_formats_[file_index],
        reinterpret_cast<const uint8_t*>(cur_buf),
        static_cast<std::size_t>(bgen_raw_geno_buf1_ptr_size_) * sizeof(uintptr_t),
        error_promp,
        raw_count_samples_[file_index]);
    const uint8_t* sample_ploidy = variant.ploidy();
    bool is_phased = variant.phased();

    // These buffers are reused across markers and threads: the OpenMP region
    // processes many markers per worker, so per-marker heap allocation would
    // dominate the cost of a small marker block.
    static thread_local std::vector<uint32_t> miss_index;
    miss_index.clear();

    uint8_t is_sex_xy = is_markers_sex_xys_[cur_buffer_index_];

    uint64_t mask = (1ULL << variant.probability_bits()) - 1;
    uint64_t dosage_sum = 0, fij_sum = 0, dosage2_sum = 0;
    uint32_t valid_n = 0;
    uint32_t valid_allele = 0;
    static thread_local std::vector<uint32_t> dosages;
    dosages.resize(keep_sample_ct_);
    uint32_t max_dos = mask * 2 + 1;
    bool has_miss = false;

    uint32_t cur_sample_ct = keep_sample_ct_;
    std::vector<uint32_t>* cur_sample_index_ptr = &sample_keep_index_;
    const int num_samples = static_cast<int>(cur_sample_ct);

    for (int j = 0; j < num_samples; j++) {
        uint32_t sindex = (*cur_sample_index_ptr)[j];
        uint8_t item_ploidy = sample_ploidy[sindex];
        if (item_ploidy > 128) {
            miss_index.push_back(j);
            has_miss = true;
            dosages[j] = max_dos;
        } else if (item_ploidy == 2) {
            BgenDosage dosage = variant.dosage_at(sindex);
            dosages[j] = dosage.value_;
            dosage_sum += dosage.value_;
            dosage2_sum += dosage.value_ * dosage.value_;
            fij_sum += dosage.fij_;
            valid_n++;
            valid_allele += 2;
        } else {
            LOGGER.e(0, "multiploidy detected in " + error_promp);
        }
    }

    double dosage_sum_half = dosage_sum;
    double dosage2_sum_half = dosage2_sum;
    if (is_sex_xy == 1) {
        for (std::size_t j = 0; j < keep_male_sample_ct_; j++) {
            uint32_t sindex = keep_male_index_[j];
            uint8_t item_ploidy = sample_ploidy[sindex];
            if (item_ploidy == 2) {
                BgenDosage dosage = variant.dosage_at(sindex);
                uint32_t prob1_true = dosage.fij_ / 2;
                dosage_sum_half -= prob1_true;
                dosage2_sum_half -= (dosage.value_ * dosage.value_ - (uint64_t)prob1_true * prob1_true);
                valid_allele--;
            }
        }
    }

    double maskd = (double)mask;
    double af = (double)dosage_sum_half / maskd / valid_allele;
    double mean;
    bool b_eff_rev = this->marker_->is_effec_rev(gbuf->extracted_marker_index_);
    if (b_eff_rev) {
        af = 1.0 - af;
    }
    double std = 2.0 * af * (1.0 - af);
    double info = 0.0;
    double mask2 = mask * mask;
    if (std < 1e-50) {
        info = 1.0;
    } else {
        double dos2_fij_sum = (double)(dosage_sum + fij_sum) / maskd - (double)dosage2_sum / mask2;
        info = 1.0 - dos2_fij_sum / (std * valid_n);
    }
    if (is_phased) {
        info = 1;
    }

    if (b_has_pre_af_) {
        af = a1_freq_[gbuf->extracted_marker_index_];
        mean = 2.0 * af;
        std = 2.0 * af * (1.0 - af);
    } else {
        if (i_dc_ == 1 && (!b_grm_)) {
            double dos_double = (double)dosage_sum / maskd;
            mean = dos_double / valid_n;
            std = ((double)dosage2_sum / mask2 - dos_double * mean) / (valid_n - 1);
        } else {
            double dos_double = (double)dosage_sum_half / maskd;
            mean = dos_double / valid_n;
            std = ((double)dosage2_sum_half / mask2 - dos_double * mean) / (valid_n - 1);
        }
    }

    double maf = std::min(af, 1.0 - af);
    if (maf >= min_maf_ && maf <= max_maf_) {
        double n_miss_rate = 1.0 * valid_n / cur_sample_ct;
        if (n_miss_rate >= d_filter_miss_ && info >= d_filter_info_) {
            gbuf->valid_ = true;
            gbuf->af_ = af;
            gbuf->n_valid_n_ = valid_n;
            gbuf->n_valid_allele_ = valid_allele;
            gbuf->info_ = is_phased ? (std::numeric_limits<double>::quiet_NaN()) : info;
            gbuf->mean_ = mean;
            gbuf->sd_ = std;
            if (b_make_geno_) {
                double mu = gbuf->mean_;
                if (std < 1.0e-50) {
                    gbuf->valid_ = false;
                    return;
                }

                static thread_local std::vector<double> dos_lookup;
                dos_lookup.resize(static_cast<std::size_t>(max_dos) + 1);
                double center_value = 0.0;
                double rdev = 1.0;
                if (!b_grm_dom_) {
                    if (b_geno_center_) {
                        center_value = mu;
                    }
                    if (b_geno_std_) {
                        rdev = sqrt(1.0 / std);
                    }

                    for (uint32_t i = 0; i < max_dos; i++) {
                        double tdos = (double)i / mask;
                        tdos = b_eff_rev ? (2.0 - tdos) : tdos;
                        dos_lookup[i] = (tdos - center_value) * rdev;
                    }
                    dos_lookup[max_dos] = (mu - center_value) * rdev;
                } else { // dominance
                    uint32_t cut05 = ceil(0.5 * mask);
                    uint32_t cut15 = ceil(1.5 * mask);
                    double psq = 0.5 * mu * mu;
                    double dos00 = b_eff_rev ? (2.0 * mu - 2.0) : 0.0;
                    double dos01 = mu;
                    double dos10 = b_eff_rev ? 0.0 : (2.0 * mu - 2.0);
                    double dosna = psq;

                    if (b_geno_center_) center_value = psq; // psq
                    if (b_geno_std_) {
                        rdev = 1.0 / std;
                    }
                    double a0 = (dos00 - center_value) * rdev;
                    double a1 = (dos01 - center_value) * rdev;
                    double a2 = (dos10 - center_value) * rdev;
                    double na = (dosna - center_value) * rdev;

                    for (uint32_t i = 0; i < cut05; i++) {
                        dos_lookup[i] = a0;
                    }
                    for (uint32_t i = cut05; i < cut15; i++) {
                        dos_lookup[i] = a1;
                    }
                    for (uint32_t i = cut15; i < max_dos; i++) {
                        dos_lookup[i] = a2;
                    }

                    dos_lookup[max_dos] = (dosna - center_value) * rdev;
                }

                gbuf->geno_.resize(cur_sample_ct);
                for (std::size_t j = 0; j < cur_sample_ct; j++) {
                    gbuf->geno_[j] = dos_lookup[dosages[j]];
                }
                // adjust for chr X;
                if (is_sex_xy == 1) {
                    double weight;
                    bool need_weight;
                    set_male_weight(weight, need_weight);
                    if (need_weight) {
                        if (b_grm_) {
                            for (std::size_t i = 0; i < keep_male_sample_ct_; i++) {
                                gbuf->geno_[keep_male_extract_index_[i]] *= weight;
                            }
                        } else {
                            double correct_weight = (weight - 1) * rdev * center_value;
                            for (std::size_t i = 0; i < keep_male_sample_ct_; i++) {
                                uint32_t cur_index = keep_male_extract_index_[i];
                                gbuf->geno_[cur_index] *= weight;
                                gbuf->geno_[cur_index] += correct_weight;
                            }
                        }
                    }
                }
            }
            if (b_make_miss_) {
                // gbuf slots are reused across marker blocks; only set bits
                // below, so clear the previous marker's mask first.
                gbuf->missing_.assign(miss_ptr_size_, 0);
                const int ptrsize = sizeof(uintptr_t) * CHAR_BIT;
                for (std::size_t j = 0; j < miss_index.size(); j++) {
                    int cur_index = miss_index[j];
                    gbuf->missing_[cur_index / ptrsize] |= (1UL << (cur_index % ptrsize));
                }
            }
            return;
        }
    }
    gbuf->valid_ = false;
}

void Geno::set_grm_mode(bool grm, bool dominace) {
    this->b_grm_ = grm;
    this->b_grm_dom_ = dominace;
}

void Geno::end_geno_double_bed() {
    delete async_buf64_;
    infra::aligned_free(keep_mask_ptr_);
    infra::aligned_free(keep_mask_inter_ptr_);

    infra::aligned_free(sex_mask_ptr_);
    infra::aligned_free(sex_mask_inter_ptr_);
    infra::aligned_free(male_mask_ptr_);
    infra::aligned_free(male_mask_inter_ptr_);
}

void Geno::end_geno_double() {
    (this->*end_geno_double_funcs_[geno_format_])();
}

void Geno::end_geno_double_bgen() {
    delete async_buf64_;
}

void Geno::end_geno_double_pgen() {
    delete async_buf64_;
}

bool Geno::get_geno_has_info() const {
    return has_info_;
}

void Geno::loop_double(const std::vector<uint32_t>& extract_index, int num_marker_buf, bool new_make_geno, bool new_geno_center, bool new_geno_std, bool new_make_miss, std::vector<std::function<void(uintptr_t* genobuf, const std::vector<uint32_t>& ex_index)>> callbacks, bool show_log) {

    pre_geno_double(num_marker_buf, new_make_geno, new_geno_center, new_geno_std, new_make_miss);
    std::thread read_thread([this, &extract_index]() { this->read_geno(extract_index); });
    // main loop

    LOGGER.ts("LOOP_GENO_PRE");
    LOGGER.ts("LOOP_GENO_TOT");
    uint32_t n_total_marker = extract_index.size();
    uint32_t n_finished_marker = 0;

    int pre_block = 0;
    cur_buffer_index_ = 0;

    while (n_finished_marker < n_total_marker) {
        uintptr_t* r_buf = nullptr;
        bool is_eof = false;
        std::tie(r_buf, is_eof) = async_buf64_->start_read();
        if (is_eof) {
            LOGGER.e(0, "the reading process reached to the end of the genotype file but couldn't finish.");
        }

        int n_marker = num_markers_read_blocks_[cur_buffer_index_];
        uint32_t end_index = n_finished_marker + n_marker;
        end_index = end_index > n_total_marker ? n_total_marker : end_index;
        std::vector<uint32_t> cur_extract_index(extract_index.begin() + n_finished_marker,
                                                extract_index.begin() + end_index);

        for (auto callback : callbacks) {
            callback(r_buf, cur_extract_index);
        }
        async_buf64_->end_read();

        n_finished_marker += n_marker;
        cur_buffer_index_ = next_buf_index(cur_buffer_index_);

        // show progress
        if (show_log) {
            int cur_block = n_finished_marker >> 14;
            if (cur_block > pre_block) {
                pre_block = cur_block;
                float time_p = LOGGER.tp("LOOP_GENO_PRE");
                if (time_p > 300) {
                    LOGGER.ts("LOOP_GENO_PRE");
                    float elapse_time = LOGGER.tp("LOOP_GENO_TOT");
                    float finished_percent = (float)n_finished_marker / n_total_marker;
                    float remain_time = (1.0 / finished_percent - 1) * elapse_time / 60;

                    std::ostringstream ss;
                    ss << std::fixed << std::setprecision(1) << finished_percent * 100 << "% Estimated time remaining " << remain_time << " min";

                    LOGGER.i(1, ss.str());
                }
            }
        }
    }
    // finished
    if (show_log) {
        std::ostringstream ss;
        ss << std::fixed << std::setprecision(1) << "100% finished in " << LOGGER.tp("LOOP_GENO_TOT") << " sec";
        LOGGER.i(1, ss.str());
        LOGGER << n_finished_marker << " SNPs have been processed." << std::endl;
    }
    read_thread.join();
    end_geno_double();
}

void Geno::open_g_files() {
    close_g_files();
    g_files_.resize(geno_files_.size());
    for (std::size_t i = 0; i < geno_files_.size(); i++) {
        std::string cur_filename = geno_files_[i];
        g_files_[i] = fopen(cur_filename.c_str(), "rb");
        if (g_files_[i] == nullptr) {
            LOGGER.e(0, "failed to open genotype [" + cur_filename + "], " + std::string(strerror(errno)));
        }
    }
}

void Geno::close_g_files() {
    for (FILE* file : g_files_) {
        if (file) fclose(file);
    }
    g_files_.resize(0);
}

void Geno::sum_geno_x(uint64_t* genobuf, int num_marker) {
    if (!os_out_.is_open()) {
        os_out_.open((opts_.out_ + ".sum").c_str());
        if (!os_out_) {
            LOGGER.e(0, "failed to open the file [" + opts_.out_ + ".sum" + "] to write");
        }
        os_out_ << "CHR\tSNP\tPOS\tA1\tA2\tAAm\tABm\tBBm\tMm\tAAf\tABf\tBBf\tMf" << std::endl;
    }

    const int num_extracted = static_cast<int>(marker_->count_extract());
    if (num_marker_freq_ >= num_extracted) return;

    int cur_num_marker_read = num_marker;
    const uint64_t* gender_mask = keep_male_mask_;
    // Expand the male mask once per block instead of per marker and word.
    std::vector<uint64_t> expanded_gender_mask(num_item_1geno_);
    for (std::size_t i = 0; i < num_item_1geno_; i++) {
        const uint64_t interleaved = fill_inter_zero(gender_mask[i]);
        expanded_gender_mask[i] = interleaved + (interleaved << 1);
    }

    std::vector<std::string> out_contents;
    out_contents.resize(cur_num_marker_read);

    #pragma omp parallel for schedule(static)
    for (int cur_marker_index = 0; cur_marker_index < cur_num_marker_read; ++cur_marker_index) {
        const uint64_t* p_buf = genobuf + cur_marker_index * num_item_1geno_;
        const SexGenoCounts counts = count_sex_geno_words(p_buf, expanded_gender_mask.data(), num_item_1geno_);

        int all_bb = counts.both_ct_;
        int all_ab = counts.even_ct_ - counts.both_ct_;
        int all_miss = counts.odd_ct_ - counts.both_ct_;
        int all_aa = num_keep_sample_ - counts.odd_ct_ - counts.even_ct_ + counts.both_ct_;

        int male_bb = counts.both_ct_m_;
        int male_ab = counts.even_ct_m_ - counts.both_ct_m_;
        int male_miss = counts.odd_ct_m_ - counts.both_ct_m_;
        int male_aa = num_male_keep_sample_ - counts.odd_ct_m_ - counts.even_ct_m_ + counts.both_ct_m_;

        std::ostringstream os;
        int raw_index_marker = num_marker_freq_ + cur_marker_index;
        os << marker_->get_marker(marker_->get_raw_index(raw_index_marker)) << "\t";
        os << male_aa << "\t" << male_ab << "\t" << male_bb << "\t" << male_miss << "\t";
        os << all_aa - male_aa << "\t" << all_ab - male_ab << "\t" << all_bb - male_bb << "\t" << all_miss - male_miss;

        out_contents[cur_marker_index] = os.str();
    }

    std::copy(out_contents.begin(), out_contents.end(), std::ostream_iterator<std::string>(os_out_, "\n"));

    num_marker_freq_ += num_marker;
}

void Geno::freq64_x(uint64_t* genobuf, int num_marker) {
    const int num_extracted = static_cast<int>(marker_->count_extract());
    if (num_marker_freq_ >= num_extracted) return;

    int cur_num_marker_read = num_marker;
    const uint64_t* gender_mask = keep_male_mask_;
    // Expand the male mask once per block instead of per marker and word.
    std::vector<uint64_t> expanded_gender_mask(num_item_1geno_);
    for (std::size_t i = 0; i < num_item_1geno_; i++) {
        expanded_gender_mask[i] = ~fill_inter_zero(gender_mask[i]);
    }

    #pragma omp parallel for schedule(static)
    for (int cur_marker_index = 0; cur_marker_index < cur_num_marker_read; ++cur_marker_index) {
        const uint64_t* p_buf = genobuf + cur_marker_index * num_item_1geno_;
        const XFreqCounts counts = count_x_freq_words(p_buf, expanded_gender_mask.data(), num_item_1geno_);

        int raw_index_marker = num_marker_freq_ + cur_marker_index;
        uint32_t cur_total_markers = total_markers_ - counts.odd_ct_m_ - counts.odd_ct_ + counts.both_ct_m_ + counts.both_ct_;

        double cur_af = 1.0 * (counts.even_ct_ + counts.both_ct_m_) / cur_total_markers;
        if (!marker_->is_effec_rev(raw_index_marker)) {
            cur_af = 1.0 - cur_af;
        }
        a1_freq_[raw_index_marker] = cur_af;
        count_markers_[raw_index_marker] = cur_total_markers;
    }
    num_marker_freq_ += num_marker;
}

union GenoProb {
    char byte_[4];
    uint32_t value_ = 0;
};

void Geno::bgen2bed(const std::vector<uint32_t>& raw_marker_index) {
    init_keep();
    LOGGER << "Old bgen 2 bed" << std::endl;
    LOGGER.ts("LOOP_BGEN_BED");
    LOGGER.ts("LOOP_BGEN_TOT");
    std::vector<uint32_t>& index_keep = pheno_->get_index_keep();

    auto buf_size = (num_raw_sample_ + 31) / 32;
    size_t buf_size_byte = buf_size * 8;

    int num_marker = 1;
    std::size_t num_markers = raw_marker_index.size();
    LOGGER << "samples: " << num_raw_sample_ << ", keep_sample: " << index_keep.size() << std::endl;
    LOGGER << "Markers: " << num_markers << std::endl;

    // Each thread reads through its own handle, and the marker header starts
    // with a seek to this iteration's offset, so the reads need no directive at
    // all. Interleave markers because ordered output otherwise holds every
    // later static chunk behind the first unfinished chunk.
    std::vector<FILE*> bgen_handles(omp_get_max_threads(), nullptr);
    for (FILE*& handle : bgen_handles) {
        handle = fopen(opts_.bgen_file_.c_str(), "rb");
        if (handle == nullptr) {
            LOGGER.e(0, "can't open [" + opts_.bgen_file_ + "] to read.");
        }
    }
    #pragma omp parallel for schedule(static, 1) ordered
    for (std::size_t index = 0; index < num_markers; index++) {
        auto raw_index = raw_marker_index[index];
        auto* packed_genotypes = new uint64_t[buf_size]();
        uint64_t byte_pos, byte_size;
        this->marker_->get_start_pos_size(raw_index, byte_pos, byte_size);
        uint32_t len_comp, len_decomp;
        char* snp_data;
        FILE* h_bgen = bgen_handles[omp_get_thread_num()];

        {
            Marker::extract_bgen_marker_info(h_bgen, byte_pos);
            const uint32_t raw_len_comp = read1_byte<uint32_t>(h_bgen);
            if (raw_len_comp < sizeof(uint32_t)) {
                LOGGER.e(0, "malformed data in " + std::to_string(raw_index) + "th SNP.");
            }
            len_comp = raw_len_comp - sizeof(uint32_t);
            len_decomp = read1_byte<uint32_t>(h_bgen);
            snp_data = new char[len_comp];
            read_bytes(h_bgen, len_comp, snp_data);
        }
        uLongf dec_size = len_decomp;

        auto* dec_data = new char[len_decomp];
        int z_result = uncompress((Bytef*)dec_data, &dec_size, (Bytef*)snp_data, len_comp);
        delete[] snp_data;
        if (z_result != Z_OK || dec_size != len_decomp) {
            LOGGER.e(0, "decompressing genotype data error in " + std::to_string(raw_index) + "th SNP.");
        }
        if (static_cast<uint64_t>(len_decomp) < static_cast<uint64_t>(num_raw_sample_) + 10) {
            LOGGER.e(0, "malformed data in " + std::to_string(raw_index) + "th SNP.");
        }

        uint32_t n_sample;
        std::memcpy(&n_sample, dec_data, sizeof(n_sample));
        if (n_sample != num_raw_sample_) {
            LOGGER.e(0, "inconsistent number of samples in " + std::to_string(raw_index) + "th SNP.");
        }
        uint16_t num_alleles;
        std::memcpy(&num_alleles, dec_data + 4, sizeof(num_alleles));
        if (num_alleles != 2) {
            LOGGER.e(0, "multi-allelic SNPs detected likely because the bgen file is malformed.");
        }

        uint8_t min_ploidy = *(uint8_t*)(dec_data + 6); // 2
        uint8_t max_ploidy = *(uint8_t*)(dec_data + 7); // 2
        uint8_t* sample_ploidy = (uint8_t*)(dec_data + 8);

        uint8_t* geno_prob = sample_ploidy + n_sample;
        uint8_t is_phased = *(geno_prob);
        uint8_t bits_prob = *(geno_prob + 1);
        uint8_t* x_prob = geno_prob + 2;
        uint32_t len_prob = len_decomp - n_sample - 10;
        if (is_phased) {
            LOGGER.e(0, "GCTA does not support phased data currently.");
        }

        int byte_per_prob = bits_prob / 8;
        int double_byte_per_prob = byte_per_prob * 2;
        if (bits_prob % 8 != 0) {
            LOGGER.e(0, "GCTA does not support probability bits other than in byte units.");
        }

        if (len_prob != double_byte_per_prob * n_sample) {
            LOGGER.e(0, "malformed data in " + std::to_string(raw_index) + "th SNP.");
        }

        uint32_t base_value = static_cast<uint32_t>((1ULL << bits_prob) - 1);

        uint8_t* buf_ptr = (uint8_t*)packed_genotypes;
        if (!opts_.dosage_call_) {
            uint32_t cut_value = ceil(base_value * opts_.hard_call_thresh_);
            for (uint32_t i = 0; i < num_keep_sample_; i++) {
                uint32_t item_byte = i >> 2;
                uint32_t move_byte = (i & 3) << 1;

                uint32_t sindex = index_keep[i];
                uint8_t item_ploidy = sample_ploidy[sindex];

                uint8_t geno_value;
                if (item_ploidy > 128) {
                    geno_value = 1;
                } else if (item_ploidy == 2) {
                    auto base = sindex * double_byte_per_prob;
                    auto base1 = base + byte_per_prob;
                    GenoProb prob_item;
                    GenoProb prob_item1;
                    for (int byte_index = 0; byte_index != byte_per_prob; byte_index++) {
                        prob_item.byte_[byte_index] = x_prob[base + byte_index];
                        prob_item1.byte_[byte_index] = x_prob[base1 + byte_index];
                    }

                    uint32_t t1 = prob_item.value_;
                    uint32_t t2 = prob_item1.value_;
                    uint32_t t3 = base_value - t1 - t2;
                    if (t1 >= cut_value) {
                        geno_value = 0;
                    } else if (t2 >= cut_value) {
                        geno_value = 2;
                    } else if (t3 >= cut_value) {
                        geno_value = 3;
                    } else {
                        geno_value = 1;
                    }
                } else {
                    LOGGER.e(0, "multi-allelic SNPs detected in the " + std::to_string(raw_index) + "th SNP.");
                }
                buf_ptr[item_byte] += geno_value << move_byte;
            }
        } else {
            uint32_t a1_upper = floor(base_value * 1.5);
            uint32_t a1_lower = ceil(base_value * 0.5);

            for (uint32_t i = 0; i < num_keep_sample_; i++) {
                uint32_t item_byte = i >> 2;
                uint32_t move_byte = (i & 3) << 1;

                uint32_t sindex = index_keep[i];
                uint8_t item_ploidy = sample_ploidy[sindex];

                uint8_t geno_value;
                if (item_ploidy > 128) {
                    // missing
                    geno_value = 1;
                } else if (item_ploidy == 2) {
                    auto base = sindex * double_byte_per_prob;
                    auto base1 = base + byte_per_prob;
                    GenoProb prob_item;
                    GenoProb prob_item1;
                    for (int byte_index = 0; byte_index != byte_per_prob; byte_index++) {
                        prob_item.byte_[byte_index] = x_prob[base + byte_index];
                        prob_item1.byte_[byte_index] = x_prob[base1 + byte_index];
                    }

                    uint32_t t1 = prob_item.value_;
                    uint32_t t2 = prob_item1.value_;
                    uint32_t dosage_a = 2 * t1 + t2;
                    if (dosage_a > a1_upper) {
                        geno_value = 0;
                    } else if (dosage_a < a1_lower) {
                        geno_value = 3;
                    } else {
                        geno_value = 2;
                    }
                } else {
                    LOGGER.e(0, " multi-allelic SNPs detected in the " + std::to_string(raw_index) + "th SNP.");
                }
                buf_ptr[item_byte] += geno_value << move_byte;
            }
        }

        #pragma omp ordered
        save_bed(packed_genotypes, num_marker);
        delete[] packed_genotypes;
        delete[] dec_data;
        if (index % 10000 == 0) {
            float time_p = LOGGER.tp("LOOP_BGEN_BED");
            if (time_p > 300) {
                LOGGER.ts("LOOP_BGEN_BED");
                float elapse_time = LOGGER.tp("LOOP_BGEN_TOT");
                float finished_percent = (float)index / num_markers;
                float remain_time = (1.0 / finished_percent - 1) * elapse_time / 60;

                std::ostringstream ss;
                ss << std::fixed << std::setprecision(1) << finished_percent * 100 << "% Estimated time remaining " << remain_time << " min";

                LOGGER.i(1, ss.str());
            }
        }
    }
    close_out();
    for (FILE* handle : bgen_handles) {
        fclose(handle);
    }
}

void Geno::save_bed(uint64_t* genobuf, int num_marker) {
    const std::string err_string = "can't write to [" + opts_.out_ + ".bed].";
    if (h_out_ == nullptr) {
        h_out_ = fopen((opts_.out_ + ".bed").c_str(), "wb");
        if (h_out_ == nullptr) {
            LOGGER.e(0, err_string);
        }
        auto* bed_header = new uint8_t[3];
        bed_header[0] = 0x6c;
        bed_header[1] = 0x1b;
        bed_header[2] = 0x01;
        if (3 != fwrite(bed_header, sizeof(uint8_t), 3, h_out_)) {
            LOGGER.e(0, err_string);
        }
        delete[] bed_header;
    }

    uint64_t base_buffer = 0;
    for (int i = 0; i < num_marker; i++) {
        uint8_t* genotype_bytes = (uint8_t*)(genobuf + base_buffer);
        if (fwrite(genotype_bytes, sizeof(uint8_t), num_byte_keep_geno1_, h_out_) != num_byte_keep_geno1_) {
            LOGGER.e(0, err_string);
        }
        base_buffer += num_item_1geno_;
    }
}

void Geno::close_out() {
    if (h_out_ != nullptr) {
        fclose(h_out_);
        h_out_ = nullptr;
    }
}

void Geno::reset_freq() {
    num_marker_freq_ = 0;
    b_freq_filtered_ = false;
}

void Geno::reset_loop() {
    reset_freq();
    num_finished_markers_ = 0;
}

void Geno::freq64(uint64_t* genobuf, int num_marker) {
    if (b_freq_filtered_) return;
    // The MCREML path calls freq64 directly, before any filter has sized the
    // frequency storage.
    if (a1_freq_.empty()) {
        a1_freq_.resize(marker_->count_extract());
        count_markers_.resize(marker_->count_extract());
        num_marker_freq_ = 0;
    }
    if (is_x_) {
        freq64_x(genobuf, num_marker);
        return;
    }

    int cur_num_marker_read = num_marker;

    #pragma omp parallel for schedule(static)
    for (int cur_marker_index = 0; cur_marker_index < cur_num_marker_read; ++cur_marker_index) {
        const uint64_t* p_buf = genobuf + cur_marker_index * num_item_1geno_;
        const AutosomeFreqCounts counts = count_autosome_freq_words(p_buf, num_item_1geno_);

        int raw_index_marker = num_marker_freq_ + cur_marker_index;

        uint32_t cur_total_markers = (total_markers_ - 2 * (counts.odd_ct_ - counts.both_ct_));
        double cur_af = 1.0 * (counts.even_ct_ + counts.both_ct_) / cur_total_markers;
        if (!marker_->is_effec_rev(raw_index_marker)) {
            cur_af = 1.0 - cur_af;
        }
        a1_freq_[raw_index_marker] = cur_af;
        count_markers_[raw_index_marker] = cur_total_markers;
    }
    num_marker_freq_ += num_marker;
}

// extracted and revised from plink2.0
// GPL v3, license detailed on github
// https://github.com/chrchang/plink-ng
void copy_quaterarr_nonempty_subset(uint64_t* raw_quaterarr[], const uint64_t* subset_mask, uint32_t raw_quaterarr_entry_ct, uint32_t subset_entry_ct, uint64_t* output_quaterarr[], const int num_marker) {
    // in plink 2.0, we probably want (0-based) bit raw_quaterarr_entry_ct of
    // subset_mask to be always allocated and unset.  This removes a few special
    // cases re: iterating past the end of arrays.
    static const uint32_t k_bits_per_word_d2 = 32;

    assert(num_marker <= MAX_MOVE_MARKERS);
    std::array<uint64_t, MAX_MOVE_MARKERS> cur_output_word;
    memset(cur_output_word.data(), 0, num_marker * sizeof(uint64_t));

    std::array<uint64_t*, MAX_MOVE_MARKERS> output_quaterarr_iter;
    std::array<uint64_t*, MAX_MOVE_MARKERS> output_quaterarr_last;
    for (int i = 0; i != num_marker; i++) {
        output_quaterarr_iter[i] = output_quaterarr[i];
        output_quaterarr_last[i] = &(output_quaterarr[i][subset_entry_ct / k_bits_per_word_d2]);
    }
    const uint32_t word_write_halfshift_end = subset_entry_ct % k_bits_per_word_d2;
    uint32_t word_write_halfshift = 0;
    // if <= 2/3-filled, use sparse copy algorithm
    // (tried copy_bitarr_subset() approach, that actually worsened things)
    if (subset_entry_ct * (3 * k1_lu) <= raw_quaterarr_entry_ct * (2 * k1_lu)) {
        uint32_t subset_mask_widx = 0;
        while (1) {
            const uint64_t cur_include_word = subset_mask[subset_mask_widx];
            if (cur_include_word) {
                uint32_t wordhalf_idx = 0;
                uint32_t cur_include_halfword = (Halfword)cur_include_word;
                while (1) {
                    if (cur_include_halfword) {
                        std::array<uint64_t, MAX_MOVE_MARKERS> raw_quaterarr_word;
                        uint32_t word_index = subset_mask_widx * 2 + wordhalf_idx;
                        for (int i = 0; i != num_marker; i++) {
                            const uint8_t* raw_data = reinterpret_cast<const uint8_t*>(raw_quaterarr[i]) + word_index * sizeof(uint64_t);
                            memcpy(&raw_quaterarr_word[i], raw_data, sizeof(uint64_t));
                        }
                        do {
                            uint32_t rqa_idx_lowbits = ctz64u(cur_include_halfword);
                            uint32_t lshift = word_write_halfshift * 2;
                            uint32_t rshift = rqa_idx_lowbits * 2;
                            for (int i = 0; i != num_marker; i++) {
                                cur_output_word[i] |= ((raw_quaterarr_word[i] >> rshift) & 3) << lshift;
                            }
                            if (++word_write_halfshift == k_bits_per_word_d2) {
                                for (int i = 0; i != num_marker; i++) {
                                    *(output_quaterarr_iter[i])++ = cur_output_word[i];
                                }
                                word_write_halfshift = 0;
                                memset(cur_output_word.data(), 0, num_marker * sizeof(uint64_t));
                            }
                            cur_include_halfword &= cur_include_halfword - 1;
                        } while (cur_include_halfword);
                    }
                    if (wordhalf_idx) {
                        break;
                    }
                    ++wordhalf_idx;
                    cur_include_halfword = cur_include_word >> k_bits_per_word_d2;
                }
                if (output_quaterarr_iter[0] == output_quaterarr_last[0]) {
                    if (word_write_halfshift == word_write_halfshift_end) {
                        if (word_write_halfshift_end) {
                            for (int i = 0; i != num_marker; i++) {
                                *(output_quaterarr_last[i]) = cur_output_word[i];
                            }
                        }
                        return;
                    }
                }
            }
            ++subset_mask_widx;
        }
    }

    std::array<const uint8_t*, MAX_MOVE_MARKERS> raw_quaterarr_iter;
    for (int i = 0; i != num_marker; i++) {
        raw_quaterarr_iter[i] = reinterpret_cast<const uint8_t*>(raw_quaterarr[i]);
    }
    while (1) {
        const uint64_t cur_include_word = *subset_mask++;
        uint32_t wordhalf_idx = 0;
        uint64_t cur_include_halfword = (Halfword)cur_include_word;
        while (1) {
            if (cur_include_halfword) {
                std::array<uint64_t, MAX_MOVE_MARKERS> raw_quaterarr_word;
                for (int i = 0; i != num_marker; i++) {
                    memcpy(&raw_quaterarr_word[i], raw_quaterarr_iter[i], sizeof(uint64_t));
                    raw_quaterarr_iter[i] += sizeof(uint64_t);
                }
                while (cur_include_halfword) {
                    uint32_t rqa_idx_lowbits = ctz64u(cur_include_halfword); // tailing zero
                    uint64_t halfword_invshifted = (~cur_include_halfword) >> rqa_idx_lowbits;
                    std::array<uint64_t, MAX_MOVE_MARKERS> raw_quaterarr_curblock_unmasked;
                    int bit_shift = rqa_idx_lowbits * 2;
                    for (int i = 0; i != num_marker; i++) {
                        raw_quaterarr_curblock_unmasked[i] = raw_quaterarr_word[i] >> bit_shift;
                    }
                    uint32_t rqa_block_len = ctz64u(halfword_invshifted); // find another keep
                    uint32_t block_len_limit = k_bits_per_word_d2 - word_write_halfshift;
                    bit_shift = 2 * word_write_halfshift;
                    for (int i = 0; i != num_marker; i++) {
                        cur_output_word[i] |= raw_quaterarr_curblock_unmasked[i] << bit_shift; // avoid overwrite current saved bits
                    }
                    if (rqa_block_len < block_len_limit) {     // 2  16
                        word_write_halfshift += rqa_block_len; // 0 2
                        bit_shift = 2 * word_write_halfshift;
                        uint64_t bit_mask = (k1_lu << bit_shift) - k1_lu;
                        for (int i = 0; i != num_marker; i++) {
                            cur_output_word[i] &= bit_mask; // mask high end, and keep low needed bits
                        }
                    } else {
                        // no need to mask, extra bits vanish off the high end
                        for (int i = 0; i != num_marker; i++) {
                            *(output_quaterarr_iter[i]++) = cur_output_word[i];
                        }
                        word_write_halfshift = rqa_block_len - block_len_limit;
                        if (word_write_halfshift) {
                            uint64_t t_mask = ((k1_lu << (2 * word_write_halfshift)) - k1_lu), mi_bit = 2 * block_len_limit;
                            for (int i = 0; i != num_marker; i++) {
                                cur_output_word[i] = (raw_quaterarr_curblock_unmasked[i] >> mi_bit) & t_mask;
                            }
                        } else {
                            // avoid potential right-shift-[word length]
                            memset(cur_output_word.data(), 0, num_marker * sizeof(uint64_t));
                        }
                    }
                    cur_include_halfword &= (~(k1_lu << (rqa_block_len + rqa_idx_lowbits))) + k1_lu;
                }
            }
            if (wordhalf_idx) {
                break;
            }
            ++wordhalf_idx;
            cur_include_halfword = cur_include_word >> k_bits_per_word_d2;
        }
        if (output_quaterarr_iter[0] == output_quaterarr_last[0]) {
            if (word_write_halfshift == word_write_halfshift_end) {
                if (word_write_halfshift_end) {
                    for (int i = 0; i != num_marker; i++) {
                        *(output_quaterarr_last[i]) = cur_output_word[i];
                    }
                }
                return;
            }
        }
    }
}

namespace {

// Geno::move_geno copies up to MAX_MOVE_MARKERS raw marker rows into this
// per-thread buffer, zero-padded to whole words. It must stay at namespace
// scope: the OpenMP workers of that loop use the buffer without passing a
// declaration inside the function, so a function-local static thread_local
// never registered its destructor on them and their buffers leaked at thread
// exit. At namespace scope every thread registers the destructor when it first
// uses the buffer.
thread_local std::vector<uint64_t> padded_marker_buf;

} // namespace

void Geno::move_geno(uint8_t* genobuf, uint64_t* keep_list, uint32_t num_raw_sample, uint32_t num_keep_sample, uint32_t num_marker, uint64_t* geno_buf) {

    const uint32_t num_byte_keep_geno = (num_keep_sample + 3) / 4;
    const uint32_t num_byte_per_marker = (num_raw_sample + 3) / 4;
    const uint32_t num_qword_per_marker = (num_byte_keep_geno + 7) / 8;
    const uint32_t padded_bytes = ((num_byte_per_marker + 7) / 8) * 8;
    const uint32_t padded_words = padded_bytes / 8;
    const bool needs_padding = (num_byte_per_marker % 8) != 0;

    const int move_markers = MAX_MOVE_MARKERS;
    #pragma omp parallel for schedule(dynamic)
    for (uint32_t index = 0; index < num_marker; index += move_markers) {
        if (needs_padding && padded_marker_buf.size() != move_markers * padded_words) {
            padded_marker_buf.resize(move_markers * padded_words);
        }
        std::array<uint64_t*, MAX_MOVE_MARKERS> pbuf;
        std::array<uint64_t*, MAX_MOVE_MARKERS> gbuf;
        int num_marker_move = 0;
        for (uint32_t i = 0; i < move_markers; i++) {
            uint32_t start_index = index + i;
            if (start_index < num_marker) {
                if (needs_padding) {
                    uint64_t* slot = padded_marker_buf.data() + i * padded_words;
                    memset(slot, 0, padded_bytes);
                    memcpy(slot, genobuf + start_index * num_byte_per_marker, num_byte_per_marker);
                    pbuf[i] = slot;
                } else {
                    pbuf[i] = (uint64_t*)(genobuf + start_index * num_byte_per_marker);
                }
                gbuf[i] = geno_buf + start_index * num_qword_per_marker;
                num_marker_move++;
            }
        }
        copy_quaterarr_nonempty_subset(pbuf.data(), keep_list, num_raw_sample, num_keep_sample, gbuf.data(), num_marker_move);
    }
}

void Geno::loop_64block(const std::vector<uint32_t>& raw_marker_index, std::vector<std::function<void(uint64_t* genobuf, int num_marker)>> callbacks, bool show_log) {
    init_keep();
    init_async_buffer();
    // show log also act as function that
    if (show_log) {
        LOGGER.i(0, "Reading PLINK BED file(s) in SNP-major format...");
        num_finished_markers_ = 0;
        if (!b_freq_filtered_) {
            num_marker_freq_ = 0;
        }
    }
    std::thread read_thread([this, &raw_marker_index]() { this->read_bed(raw_marker_index); });

    uint8_t* r_buf = nullptr;
    bool is_eof = false;
    int cur_num_marker_read;

    if (show_log) {
        LOGGER.ts("LOOP_GENO_TOT");
        LOGGER.ts("LOOP_GENO_PRE");
    }
    int cur_num_blocks = (raw_marker_index.size() + Geno::MARKERS_PER_BLOCK - 1) / Geno::MARKERS_PER_BLOCK;

    auto* geno_buf = new uint64_t[num_item_geno_buffer_];
    for (int cur_block = 0; cur_block < cur_num_blocks; ++cur_block) {
        std::tie(r_buf, is_eof) = async_buffer_->start_read();

        if (is_eof && cur_block != (cur_num_blocks - 1)) {
            LOGGER.e(0, "the reading process reached to the end of the BED file but couldn't finish.");
        }
        // correct the marker read;
        if (cur_block == (cur_num_blocks - 1)) {
            cur_num_marker_read = raw_marker_index.size() - Geno::MARKERS_PER_BLOCK * cur_block;
        } else {
            cur_num_marker_read = Geno::MARKERS_PER_BLOCK;
        }

        move_geno(r_buf, keep_mask_, num_raw_sample_, num_keep_sample_, cur_num_marker_read, geno_buf);
        async_buffer_->end_read();

        for (auto callback : callbacks) {
            callback(geno_buf, cur_num_marker_read);
        }

        num_finished_markers_ += cur_num_marker_read;
        if (show_log && cur_block % 100 == 0) {
            float time_p = LOGGER.tp("LOOP_GENO_PRE");
            if (time_p > 300) {
                LOGGER.ts("LOOP_GENO_PRE");
                float elapse_time = LOGGER.tp("LOOP_GENO_TOT");
                float finished_percent = (float)cur_block / cur_num_blocks;
                float remain_time = (1.0 / finished_percent - 1) * elapse_time / 60;

                std::ostringstream ss;
                ss << std::fixed << std::setprecision(1) << finished_percent * 100 << "% Estimated time remaining " << remain_time << " min";

                LOGGER.i(1, ss.str());
            }
        }
    }
    read_thread.join();
    delete[] geno_buf;
    if (show_log) {
        std::ostringstream ss;
        ss << std::fixed << std::setprecision(1) << "100% finished in " << LOGGER.tp("LOOP_GENO_TOT") << " sec";
        LOGGER.i(1, ss.str());
    }
}

void Geno::make_marker_x(uint64_t* genobuf, int cur_marker, double* genotype_values, bool center, bool std, uint32_t num_sample) {
    const uint32_t n_actual_sample = (num_sample == 0) ? num_keep_sample_ : num_sample;
    const uint32_t num_item_n_sample = (n_actual_sample + 31) / 32;
    const uint32_t last_sample = (n_actual_sample % 32 == 0) ? 32 : (n_actual_sample % 32);
    const uint32_t last_8block = last_sample / 4;
    const uint32_t last_2block = last_sample % 4;

    uint32_t cur_raw_marker = num_finished_markers_ + cur_marker;
    uint64_t* cur_buf = genobuf + cur_marker * num_item_1geno_;
    double af = a1_freq_[cur_raw_marker];
    double mu = 2.0 * af;
    double center_value = 0.0;
    if (center) {
        center_value = mu;
    }
    double rdev = 1.0;
    if (std) {
        double dev = mu * (1.0 - af);
        rdev = (dev < 1.0e-50) ? 0 : sqrt(1.0 / dev);
    }

    double g1_lookup[4];
    g1_lookup[0] = (2.0 - center_value) * rdev;
    g1_lookup[1] = (mu - center_value) * rdev;
    g1_lookup[2] = (1.0 - center_value) * rdev;
    g1_lookup[3] = (0.0 - center_value) * rdev;

    double g_lookup[256][4];
    for (uint16_t i = 0; i <= 255; i++) {
        for (uint16_t j = 0; j < 4; j++) {
            g_lookup[i][j] = g1_lookup[(i >> (2 * j)) & 3];
        }
    }

    int sub_index = 0;
    uint32_t index = 0;
    for (; index < num_item_n_sample - 1; index++) {
        uint64_t geno = cur_buf[index];
        int move_bit = 0;
        for (int ri = 0; ri < 8; ri++) {
            uint8_t geno_temp = (uint8_t)(geno >> move_bit);
            genotype_values[sub_index] = g_lookup[geno_temp][0];
            genotype_values[sub_index + 1] = g_lookup[geno_temp][1];
            genotype_values[sub_index + 2] = g_lookup[geno_temp][2];
            genotype_values[sub_index + 3] = g_lookup[geno_temp][3];
            move_bit += 8;
            sub_index += 4;
        }
    }
    // last geno
    uint64_t geno = cur_buf[index];
    int move_bit = 0;
    for (std::size_t ri = 0; ri < last_8block; ri++) {
        uint8_t geno_temp = (uint8_t)(geno >> move_bit);
        genotype_values[sub_index] = g_lookup[geno_temp][0];
        genotype_values[sub_index + 1] = g_lookup[geno_temp][1];
        genotype_values[sub_index + 2] = g_lookup[geno_temp][2];
        genotype_values[sub_index + 3] = g_lookup[geno_temp][3];
        move_bit += 8;
        sub_index += 4;
    }
    // last 4
    // When the last word is full, move_bit reaches 64; a shift by the word
    // width is undefined, and the value is not needed because last_2block is 0.
    uint8_t geno_temp = (last_2block > 0) ? (uint8_t)(geno >> move_bit) : 0;
    for (std::size_t ri = 0; ri < last_2block; ri++) {
        genotype_values[sub_index + ri] = g_lookup[geno_temp][ri];
    }
}

void Geno::set_maf(double val) {
    if (val < 0) {
        LOGGER.e(0, "MAF can't be negative: " + std::to_string(val));
    }
    this->min_maf_ = val * (1.0 - MAF_EPSILON);
    deter_filter_maf();
}

double Geno::get_maf() const {
    return this->min_maf_;
}

double Geno::get_filter_info() const {
    return this->d_filter_info_;
}

double Geno::get_filter_miss() const {
    return this->d_filter_miss_;
}

void Geno::deter_filter_maf() const {
    if (max_maf_ < min_maf_) {
        LOGGER.e(0, "the value specified for --max-maf can't be smaller than that for --min-maf");
    }
}

void Geno::set_max_maf(double val) {
    if (val <= 0 || val > 0.5) {
        LOGGER.e(0, "the value specified for --max-maf can't be negative or larger than 0.5");
    }
    this->max_maf_ = val * (1.0 + MAF_EPSILON);
    deter_filter_maf();
}

void Geno::set_filter_info(double val) {
    this->d_filter_info_ = val;
}

void Geno::set_filter_miss(double val) {
    this->d_filter_miss_ = val;
}

void Geno::process_freq() {
    std::string name_out = opts_.out_ + ".frq";
    int buf_size = 23068672;
    os_buf_.resize(buf_size);
    os_out_.rdbuf()->pubsetbuf(&os_buf_[0], buf_size);

    os_out_.open(name_out.c_str());
    if (!os_out_) {
        LOGGER.e(0, "cannot open the file [" + name_out + "] to write.");
    }
    os_out_ << "CHR\tSNP\tPOS\tA1\tA2\tAF\tNCHROBS";
    if (has_info_) {
        os_out_ << "\tINFO";
    }
    os_out_ << "\n";

    LOGGER << "Computing allele frequencies and saving them to [" << name_out << "]..." << std::endl;

    int n_marker = 128;
    std::vector<uint32_t> extract_index(marker_->count_extract());
    std::iota(extract_index.begin(), extract_index.end(), 0);

    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> call_backs;
    call_backs.emplace_back(std::bind(&Geno::freq_func, this, std::placeholders::_1, std::placeholders::_2));

    num_marker_output_ = 0;
    loop_double(extract_index, n_marker, false, false, false, false, call_backs);

    os_out_.flush();
    os_out_.close();
    LOGGER << "Saved " << num_marker_output_ << " SNPs." << std::endl;
}

void Geno::process_recodet() {
    std::string name_out = opts_.out_ + ".xmat";
    int buf_size = 23068672;
    os_buf_.resize(buf_size);
    os_out_.rdbuf()->pubsetbuf(&os_buf_[0], buf_size);

    os_out_.open(name_out.c_str());
    if (!os_out_) {
        LOGGER.e(0, "cannot open the file [" + name_out + "] to write.");
    }
    os_out_ << "CHR\tSNP\tPOS\tA1\tA2\tAF\tNCHROBS";
    if (has_info_) {
        os_out_ << "\tINFO";
    }

    LOGGER << "Recoding genotypes and saving them to [" << name_out << "]..." << std::endl;
    uint32_t n_sample = pheno_->count_keep();
    std::vector<std::string> pheno_id = pheno_->get_id(0, n_sample - 1, "|");

    for (auto& phen_item : pheno_id) {
        os_out_ << "\t" << phen_item;
    }
    os_out_ << "\n";

    int n_marker = 128;
    bool center, std, save_miss;
    if (opts_.recode_method_ == "std") {
        center = true;
        std = true;
        save_miss = false;
    } else if (opts_.recode_method_ == "nomiss") {
        center = false;
        std = false;
        save_miss = false;
    } else if (opts_.recode_method_ == "raw") {
        center = false;
        std = false;
        save_miss = true;
    }
    b_recode_save_miss_ = save_miss;

    std::vector<uint32_t> extract_index(marker_->count_extract());
    std::iota(extract_index.begin(), extract_index.end(), 0);

    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> call_backs;
    call_backs.emplace_back(std::bind(&Geno::recode_func, this, std::placeholders::_1, std::placeholders::_2));

    num_marker_output_ = 0;
    loop_double(extract_index, n_marker, true, center, std, save_miss, call_backs);

    os_out_.flush();
    os_out_.close();
    LOGGER << "Saved " << num_marker_output_ << " SNPs." << std::endl;
}

void Geno::freq_func(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    int num_marker = marker_index.size();
    std::vector<uint8_t> is_valids(num_marker);
    std::vector<double> af(num_marker);
    std::vector<uint32_t> n_valid_allele(num_marker);
    std::vector<double> info(num_marker);
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < num_marker; i++) {
        uint32_t cur_marker = marker_index[i];
        GenoBufItem item;
        item.extracted_marker_index_ = cur_marker;

        get_geno_double(genobuf, i, &item);
        is_valids[i] = item.valid_;
        if (item.valid_) {
            af[i] = item.af_;
            n_valid_allele[i] = item.n_valid_allele_;
            info[i] = item.info_;
        }
    }
    // output
    for (int i = 0; i != num_marker; i++) {
        if (is_valids[i]) {
            num_marker_output_++;
            os_out_ << marker_->get_marker_str_extract(marker_index[i]) << "\t" << af[i]
                    << "\t" << n_valid_allele[i];
            if (has_info_) os_out_ << "\t" << info[i];
            os_out_ << "\n";
        }
    }
}

void Geno::recode_func(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    int num_marker = marker_index.size();
    #pragma omp parallel for ordered schedule(static, 1)
    for (int i = 0; i < num_marker; i++) {
        uint32_t cur_marker = marker_index[i];
        GenoBufItem item;
        item.extracted_marker_index_ = cur_marker;

        get_geno_double(genobuf, i, &item);
        if (!item.valid_) continue;

        // Formatting is independent per marker; ordered output only needs to
        // serialize the counter and the completed line.
        std::ostringstream line;
        line << marker_->get_marker_str_extract(cur_marker) << "\t"
             << item.af_ << "\t" << item.n_valid_allele_;
        if (has_info_) line << "\t" << item.info_;
        for (std::size_t j = 0; j < keep_sample_ct_; j++) {
            line << "\t";
            if (b_recode_save_miss_ && (item.missing_[j / 64] & (1UL << (j % 64)))) {
                line << "NA";
            } else {
                line << item.geno_[j];
            }
        }
        line << "\n";

        #pragma omp ordered
        {
            num_marker_output_++;
            os_out_ << line.str();
        }
    }
}

void Geno::configure_input(const InputOptions& options) {
    // Clear the loader state first so repeated in-process runs cannot inherit
    // input files or modifiers from a previous one.
    options_.clear();
    options_d_.clear();
    process_functions_.clear();

    if (!options.bfile_.empty()) {
        options_["geno_file"] = options.bfile_ + ".bed";
    }
    if (!options.mbfile_.empty()) {
        // The loader stores the multi-fileset list as one tab-joined string;
        // reuse the shared list reader for identical parsing and dedup.
        std::map<std::string, std::vector<std::string>> mbfile_option;
        mbfile_option["--mbfile"] = {options.mbfile_};
        add_m_file_lists_option("m_file", ".bed", "--mbfile", mbfile_option, options_);
    }
    if (!options.bgen_file_.empty()) {
        // The raw parser registered --bgen without a suffix.
        options_["bgen_file"] = options.bgen_file_;
    }
    if (!options.mbgen_file_.empty()) {
        options_["mbgen_file"] = read_multi_file_list(options.mbgen_file_, ".bgen");
    }
    if (!options.pfile_.empty()) {
        options_["pgen_file"] = options.pfile_ + ".pgen";
    }
    if (!options.bpfile_.empty()) {
        options_["pgen_file"] = options.bpfile_ + ".pgen";
    }
    if (!options.mpfile_.empty()) {
        options_["mpgen_file"] = read_multi_file_list(options.mpfile_, ".pgen");
    }
    if (!options.mbpfile_.empty()) {
        options_["mpgen_file"] = read_multi_file_list(options.mbpfile_, ".pgen");
    }
    options_d_["min_maf"] = options.maf_;
    options_d_["max_maf"] = options.max_maf_;
    options_d_["geno_rate"] = options.geno_rate_;
    options_d_["dos_dc"] = options.dosage_compensation_;
    options_d_["info_score"] = options.info_score_;
    options_d_["hard_call_thresh"] = options.hard_call_thresh_;
    if (options.dosage_call_) {
        options_["dosage_call"] = "true";
    }
    if (!options.update_freq_file_.empty()) {
        options_["update_freq_file"] = options.update_freq_file_;
    }
}

void Geno::process_main() {
    std::vector<std::function<void(uint64_t*, int)>> call_backs;
    for (auto& process_function : process_functions_) {
        if (process_function == "freq") {
            Pheno pheno;
            Marker marker;
            Geno geno(&pheno, &marker);
            geno.process_freq();
        }
        if (process_function == "recodet") {
            Pheno pheno;
            Marker marker;
            Geno geno(&pheno, &marker);
            geno.process_recodet();
        }

        if (process_function == "make_bed") {
            Pheno pheno;
            Marker marker;
            Geno geno(&pheno, &marker);
            geno.filter_maf();
            std::string filename = options_["out"];
            pheno.save_pheno(filename + ".fam");
            marker.save_marker(filename + ".bim");
            LOGGER.i(0, "Saving genotype to PLINK binary PED format [" + filename + ".bed]...");
            call_backs.emplace_back(std::bind(&Geno::save_bed, &geno, std::placeholders::_1, std::placeholders::_2));
            geno.loop_64block(marker.get_extract_index(), call_backs);
            geno.close_out();
            LOGGER.i(0, "Genotype has been saved.");
        }

        if (process_function == "make_bed_bgen") {
            Pheno pheno;
            Marker marker;
            Geno geno(&pheno, &marker);
            std::string filename = options_["out"];
            pheno.save_pheno(filename + ".fam");
            marker.save_marker(filename + ".bim");
            LOGGER.i(0, "Converting bgen to PLINK binary PED format [" + filename + ".bed]...");
            geno.bgen2bed(marker.get_extract_index());
            LOGGER.i(0, "Genotype has been saved.");
        }

        if (process_function == "sum_geno_x") {
            Pheno pheno;
            Marker marker;
            Geno geno(&pheno, &marker);
            geno.filter_maf();
            LOGGER.i(0, "Summing up genotypes based on sex");
            call_backs.emplace_back(std::bind(&Geno::sum_geno_x, &geno, std::placeholders::_1, std::placeholders::_2));
            geno.loop_64block(marker.get_extract_index(), call_backs);
            LOGGER.i(0, "Summary has been saved.");
        }
    }
}

void Geno::process_data(const DataOperationOptions& options) {
    // Typed next-CLI operations share the existing module state without
    // serializing legacy flags; clear it so repeated in-process calls cannot
    // inherit another operation's input or modifiers.
    options_.clear();
    options_d_.clear();
    process_functions_.clear();
    Pheno::options_.clear();
    Marker::options_.clear();
    Marker::options_i_.clear();

    options_["out"] = options.output_prefix_;

    if (!options.bfile_.empty()) {
        Pheno::options_["pheno_file"] = options.bfile_ + ".fam";
        Marker::options_["marker_file"] = options.bfile_ + ".bim";
        options_["geno_file"] = options.bfile_ + ".bed";
    }
    if (!options.mbfile_.empty()) {
        // Each module reads the shared list with its own suffix, like the
        // typed loader paths do.
        Pheno::options_["mpheno_file"] = read_multi_file_list(options.mbfile_, ".fam");
        Marker::options_["m_file"] = read_multi_file_list(options.mbfile_, ".bim");
        options_["m_file"] = read_multi_file_list(options.mbfile_, ".bed");
    }

    // The bfile/mbfile default names can be overridden by explicit metadata
    // files; --bim/--fam register without a suffix and so do these fields.
    if (!options.bim_file_.empty()) Marker::options_["marker_file"] = options.bim_file_;
    if (!options.fam_file_.empty()) Pheno::options_["pheno_file"] = options.fam_file_;
    if (!options.phenotype_file_.empty()) {
        Pheno::options_["qpheno_file"] = options.phenotype_file_;
        // Column index of the trait; 1 matches the Pheno constructor default.
        Pheno::options_["mpheno"] = std::to_string(options.selected_trait_);
    }

    if (!options.keep_file_.empty()) Pheno::options_["keep_file"] = options.keep_file_;
    if (!options.remove_file_.empty()) Pheno::options_["remove_file"] = options.remove_file_;
    if (!options.update_sex_file_.empty()) Pheno::options_["sex_file"] = options.update_sex_file_;

    if (!options.extract_file_.empty()) Marker::options_["extract_file"] = options.extract_file_;
    if (!options.exclude_file_.empty()) Marker::options_["exclude_file"] = options.exclude_file_;
    if (!options.update_ref_allele_file_.empty()) Marker::options_["update_ref_allele_file"] = options.update_ref_allele_file_;
    if (!options.update_freq_file_.empty()) options_["update_freq_file"] = options.update_freq_file_;

    // BGEN/PGEN sources, mirroring the raw --bgen/--mbgen/--pfile/--bpfile/
    // --mpfile/--mbpfile registrations key for key: --bgen registered without
    // a suffix, the list flags expanded each prefix with the reader's suffix.
    if (!options.bgen_file_.empty()) {
        options_["bgen_file"] = options.bgen_file_;
        Marker::options_["bgen_file"] = options.bgen_file_;
    }
    if (!options.mbgen_file_.empty()) {
        options_["mbgen_file"] = read_multi_file_list(options.mbgen_file_, ".bgen");
        Marker::options_["mbgen_file"] = options_["mbgen_file"];
    }
    if (!options.sample_file_.empty()) {
        Pheno::options_["sample_file"] = options.sample_file_;
    }
    if (!options.pfile_.empty()) {
        options_["pgen_file"] = options.pfile_ + ".pgen";
        Marker::options_["pvar_file"] = options.pfile_ + ".pvar";
        Pheno::options_["psam_file"] = options.pfile_ + ".psam";
    }
    if (!options.bpfile_.empty()) {
        options_["pgen_file"] = options.bpfile_ + ".pgen";
        Marker::options_["marker_file"] = options.bpfile_ + ".bim";
        Pheno::options_["pheno_file"] = options.bpfile_ + ".fam";
    }
    if (!options.mpfile_.empty()) {
        options_["mpgen_file"] = read_multi_file_list(options.mpfile_, ".pgen");
        Marker::options_["m_pvar"] = read_multi_file_list(options.mpfile_, ".pvar");
        Pheno::options_["mpsam_file"] = read_multi_file_list(options.mpfile_, ".psam");
    }
    if (!options.mbpfile_.empty()) {
        options_["mpgen_file"] = read_multi_file_list(options.mbpfile_, ".pgen");
        Marker::options_["m_file"] = read_multi_file_list(options.mbpfile_, ".bim");
        Pheno::options_["mpsam_file"] = read_multi_file_list(options.mbpfile_, ".psam");
    }

    options_d_["min_maf"] = options.maf_;
    options_d_["max_maf"] = options.max_maf_;
    options_d_["geno_rate"] = options.geno_rate_;
    options_d_["info_score"] = options.info_score_;
    options_d_["dos_dc"] = options.dos_dc_;
    options_d_["hard_call_thresh"] = options.hard_call_thresh_;
    if (options.dosage_call_) {
        options_["dosage_call"] = "true";
    }

    Marker::options_i_["last_chr_autosome"] = options.autosome_num_;
    Marker::options_i_["last_chr"] = options.autosome_num_ + 4;
    Marker::options_i_["start_chr"] = 0;
    Marker::options_i_["end_chr"] = Marker::options_i_["last_chr"];
    if (options.autosome_) {
        Marker::options_i_["start_chr"] = 1;
        Marker::options_i_["end_chr"] = options.autosome_num_;
    }
    if (options.chr_start_ != 0) {
        Marker::options_i_["start_chr"] = options.chr_start_;
        Marker::options_i_["end_chr"] = options.chr_end_ == 0 ? options.chr_start_ : options.chr_end_;
    }

    switch (options.operation_) {
    case DataOperation::MakeBed:
        // The raw parser routed --bgen input to the bgen2bed converter and
        // everything else to the BED block loop; keep that selection.
        if (options_.find("bgen_file") != options_.end()) {
            process_functions_.emplace_back("make_bed_bgen");
        } else {
            process_functions_.emplace_back("make_bed");
        }
        break;
    case DataOperation::Frequency:
        process_functions_.emplace_back("freq");
        break;
    case DataOperation::FrequencyX:
        process_functions_.emplace_back("freq");
        Pheno::options_["filter_sex"] = "yes";
        Marker::options_i_["start_chr"] = options.autosome_num_ + 1;
        Marker::options_i_["end_chr"] = options.autosome_num_ + 1;
        options_["sex"] = "yes";
        break;
    case DataOperation::RecodeRaw:
        process_functions_.emplace_back("recodet");
        options_["recode_method"] = "raw";
        break;
    case DataOperation::RecodeNomiss:
        process_functions_.emplace_back("recodet");
        options_["recode_method"] = "nomiss";
        break;
    case DataOperation::RecodeStd:
        process_functions_.emplace_back("recodet");
        options_["recode_method"] = "std";
        break;
    case DataOperation::SumGenoX:
        process_functions_.emplace_back("sum_geno_x");
        Pheno::options_["filter_sex"] = "yes";
        Marker::options_i_["start_chr"] = options.autosome_num_ + 1;
        Marker::options_i_["end_chr"] = options.autosome_num_ + 1;
        options_["sex"] = "yes";
        break;
    }

    process_main();
}
