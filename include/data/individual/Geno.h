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

#pragma once
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include "infra/AsyncBuffer.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

struct GenoBufItem {
    // in
    uint32_t extracted_marker_index_; // for allele lookup

    // out
    bool valid_;
    std::vector<double> geno_;
    std::vector<uintptr_t> missing_;
    double af_;
    double mean_;
    double sd_; // std^2
    double info_;
    uint32_t n_valid_n_;
    uint32_t n_valid_allele_;
};

class Geno {
  public:
    static constexpr int MARKERS_PER_BLOCK = 120;

    // Typed construction options for the reader, mirroring the neutral
    // loader-state map keys. Multi-file entries keep the
    // delimiter-separated string that the constructor splits.
    struct Options {
        std::string bed_file_;          // --bfile ("geno_file")
        std::string multi_bed_file_;    // --mbfile ("m_file")
        std::string pgen_file_;         // --pfile/--bpfile
        std::string multi_pgen_file_;   // --mpfile/--mbpfile ("mpgen_file")
        std::string bgen_file_;         // --bgen
        std::string multi_bgen_file_;   // --mbgen ("mbgen_file")
        std::string update_freq_file_;  // --update-freq
        std::string out_;               // --out prefix used by freq/recode/sum outputs
        std::string recode_method_;     // --recodet method: nomiss, raw or std
        double min_maf_ = 0.0;          // --maf
        double max_maf_ = 0.5;          // --max-maf
        double geno_rate_ = 1.0;        // --geno
        double info_score_ = 0.0;       // --info
        double dos_dc_ = -1.0;          // --dc (-1 equal variance, 0 no, 1 full compensation)
        double hard_call_thresh_ = 0.9; // --hard-call-thresh
        bool dosage_call_ = false;      // --dosage-call
        bool sex_mode_ = false;         // --filter-sex/--sum-geno-x ("sex")
    };

    Geno(Pheno* initial_pheno, Marker* initial_marker);
    Geno(Pheno* initial_pheno, Marker* initial_marker, const Options& options);
    Geno(const Geno&) = delete;
    Geno& operator=(const Geno&) = delete;
    ~Geno();
    void loop_64block(const std::vector<uint32_t>& raw_marker_index, std::vector<std::function<void(uint64_t* genobuf, int num_marker)>> callbacks = std::vector<std::function<void(uint64_t* genobuf, int num_marker)>>(), bool show_log = true);
    void freq64(uint64_t* genobuf, int num_marker);
    void save_bed(uint64_t* genobuf, int num_marker);
    void sum_geno_x(uint64_t* genobuf, int num_marker);
    void close_out();
    void init_keep();
    void freq64_x(uint64_t* genobuf, int num_marker);
    void reset_freq();
    void reset_loop();
    void set_maf(double val);
    void set_max_maf(double val);
    void set_filter_info(double val);
    void set_filter_miss(double val);
    double get_filter_info() const;
    double get_maf() const;
    double get_filter_miss() const;

    void make_marker_x(uint64_t* genobuf, int cur_marker, double* genotype_values, bool center, bool std, uint32_t num_sample = 0);
    static void move_geno(uint8_t* raw_genobuf, uint64_t* keep_list, uint32_t num_raw_sample,
                          uint32_t num_keep_sample, uint32_t num_marker, uint64_t* geno_buf);

    enum class DataOperation { MakeBed,
                               Frequency,
                               FrequencyX,
                               RecodeRaw,
                               RecodeNomiss,
                               RecodeStd,
                               SumGenoX };

    struct DataOperationOptions {
        DataOperation operation_ = DataOperation::Frequency;
        std::string output_prefix_;
        std::string bfile_;
        std::string mbfile_;
        // Raw-compatible BGEN and PGEN sources; suffixes mirror the raw
        // --bgen/--mbgen/--pfile/--bpfile/--mpfile/--mbpfile state keys.
        std::string bgen_file_;   // full .bgen path
        std::string mbgen_file_;  // file of .bgen prefixes
        std::string sample_file_; // --sample for BGEN input
        std::string pfile_;       // pgen/pvar/psam prefix
        std::string bpfile_;      // fam/bim/pgen prefix
        std::string mpfile_;      // file of pgen/pvar/psam prefixes
        std::string mbpfile_;     // file of fam/bim/pgen prefixes
        std::string bim_file_;
        std::string fam_file_;
        std::string phenotype_file_;
        int selected_trait_ = 1;
        std::string keep_file_;
        std::string remove_file_;
        std::string extract_file_;
        std::string exclude_file_;
        std::string update_ref_allele_file_;
        std::string update_freq_file_;
        std::string update_sex_file_;
        int chr_start_ = 0;
        int chr_end_ = 0;
        bool autosome_ = false;
        int autosome_num_ = 22;
        double maf_ = 0.0;
        double max_maf_ = 0.5;
        double geno_rate_ = 1.0;
        // Genotype calling and QC of the raw --info/--dc/--hard-call-thresh/
        // --dosage-call flags; consumed by the BGEN reader, bgen2bed and the
        // transposed recode.
        double info_score_ = 0.0;
        double dos_dc_ = -1.0;
        double hard_call_thresh_ = 0.9;
        bool dosage_call_ = false;
    };

    // Typed direct-call entry for the data operations; fills the neutral
    // loader state and dispatches through the shared process_main.
    static void process_data(const DataOperationOptions& options);
    bool filter_maf(bool inclusive_bounds = false);

    // CLI-neutral genotype input for the v2 loaders; configure_input()
    // replaces the static loader state with typed fields. BGEN/PGEN sources
    // keep the raw flag shapes: bgen_file_ is the full .bgen path,
    // mbgen_file_/mpfile_/mbpfile_ are prefix-list files the loader expands,
    // pfile_/bpfile_ are prefixes the loader suffixes.
    // dosage_compensation_ follows --dc: -1 default equal
    // variance, 0 none, 1 full.
    struct InputOptions {
        std::string bfile_;
        std::string mbfile_;
        std::string bgen_file_;
        std::string mbgen_file_;
        std::string pfile_;
        std::string bpfile_;
        std::string mpfile_;
        std::string mbpfile_;
        double maf_ = 0.0;
        double max_maf_ = 0.5;
        double geno_rate_ = 1.0;
        double info_score_ = 0.0;
        int dosage_compensation_ = -1;
        double hard_call_thresh_ = 0.9;
        bool dosage_call_ = false;
        std::string update_freq_file_;
    };
    static void configure_input(const InputOptions& options);

    // new loop subset manner
    void pre_geno_double(int num_marker_buf, bool new_make_geno, bool new_geno_center, bool new_geno_std, bool new_make_miss);
    void get_geno_double(uintptr_t* genobuf, int buf_index, GenoBufItem* gbuf);
    void end_geno_double();

    void loop_double(const std::vector<uint32_t>& extract_index, int num_marker_buf, bool new_make_geno, bool new_geno_center, bool new_geno_std, bool new_make_miss, std::vector<std::function<void(uintptr_t* genobuf, const std::vector<uint32_t>& ex_index)>> callbacks = std::vector<std::function<void(uintptr_t* genobuf, const std::vector<uint32_t>& ex_index)>>(), bool show_log = true);

    bool get_geno_has_info() const;

    void set_grm_mode(bool grm, bool dominace);

  private:
    Pheno* pheno_;
    Marker* marker_;
    FILE* h_out_ = nullptr;
    int64_t num_byte_per_marker_;
    int64_t num_byte_buffer_;
    int num_finished_markers_ = 0;
    int num_marker_freq_ = 0;
    bool b_freq_filtered_ = false;
    AsyncBuffer<uint8_t>* async_buffer_ = nullptr;

    std::vector<double> a1_freq_;
    std::vector<uint32_t> count_markers_;
    uint32_t total_markers_;

    static std::map<std::string, std::string> options_;
    static std::map<std::string, double> options_d_;
    static std::vector<std::string> process_functions_;
    // Shared dispatcher behind process_data; the neutral loader state above
    // selects the operation.
    static void process_main();
    // Typed view of the neutral loader state; feeds the two-argument ctor.
    static Options state_options();

    Options opts_; // typed options snapshot for the constructed instance

    void read_bed(const std::vector<uint32_t>& raw_marker_index);

    void init_af(std::string allele_file_name);
    void init_async_buffer();
    uint64_t num_item_1geno_;
    uint64_t num_raw_sample_;
    uint64_t num_keep_sample_;
    uint64_t num_byte_keep_geno1_;
    uint64_t num_male_keep_sample_;
    uint64_t num_item_geno_buffer_;
    uint64_t* keep_mask_ = nullptr;
    uint64_t* keep_male_mask_ = nullptr;
    bool is_x_;
    void bgen2bed(const std::vector<uint32_t>& raw_marker_index);

    friend class LD;

    // seq read start;
    std::string geno_format_ = "";
    std::vector<std::string> geno_files_;
    std::vector<FILE*> g_files_;
    std::vector<int> compress_formats_;
    std::vector<uint32_t> raw_count_samples_;
    std::vector<uint32_t> raw_count_snps_;
    std::vector<uint32_t> sample_keep_index_;

    bool b_has_pre_af_ = false;
    int num_marker_block_;

    double min_maf_ = 0.0;
    double max_maf_ = 0.5;
    double d_filter_info_ = 0;
    double d_filter_miss_ = 0; // 1 - missingrate
    void deter_filter_maf() const;

    void open_g_files();
    void close_g_files();

    // TODO:  X chromosome not work

    /**** for subset reading ****
     * ****/

    using PreGenoDoubleFunc = void (Geno::*)();
    using PreGenoDoubleFuncs = std::unordered_map<std::string, PreGenoDoubleFunc>;

    using GetGenoDoubleFunc = void (Geno::*)(uintptr_t* genobuf, int idx, GenoBufItem* gbuf);
    using GetGenoDoubleFuncs = std::unordered_map<std::string, GetGenoDoubleFunc>;

    using EndGenoDoubleFunc = void (Geno::*)(void);
    using EndGenoDoubleFuncs = std::unordered_map<std::string, EndGenoDoubleFunc>;

    using ReadGenoFunc = void (Geno::*)(const std::vector<uint32_t>& extract_index);
    using ReadGenoFuncs = std::unordered_map<std::string, ReadGenoFunc>;

    PreGenoDoubleFuncs pre_geno_double_funcs_;
    GetGenoDoubleFuncs get_geno_double_funcs_;
    EndGenoDoubleFuncs end_geno_double_funcs_;
    ReadGenoFuncs read_geno_funcs_;

    void read_geno(const std::vector<uint32_t>& extract_index);

    bool has_info_ = false;
    AsyncBuffer<uintptr_t>* async_buf64_ = nullptr;

    bool b_make_geno_;
    bool b_geno_center_;
    bool b_geno_std_;
    bool b_make_miss_;
    bool b_grm_ = false;
    bool b_grm_dom_ = false;
    int i_grm_dc_ = -1; // 0 no male dosage comp; 1 full comp; //default value shall be -1, equal variance
    int i_dc_ = 1;
    bool f_std_ = false;
    void set_male_weight(double& weight, bool& need_weight) const; // set the male weight by bGRM, dc specity

    int cur_buffer_index_;
    std::vector<int> num_markers_read_blocks_;
    std::vector<uint8_t> is_markers_sex_xys_;
    std::vector<int> file_index_buf_;
    std::vector<int32_t> base_index_lookup_;

    // BED format;
    void pre_geno_double_bed();
    void get_geno_double_bed(uintptr_t* genobuf, int idx, GenoBufItem* gbuf);
    void end_geno_double_bed();
    void read_geno_bed(const std::vector<uint32_t>& extract_index);
    // BGEN format;
    void pre_geno_double_bgen();
    void get_geno_double_bgen(uintptr_t* genobuf, int idx, GenoBufItem* gbuf);
    void end_geno_double_bgen();
    void read_geno_bgen(const std::vector<uint32_t>& extract_index);
    // PGEN format;
    void pre_geno_double_pgen();
    void get_geno_double_pgen(uintptr_t* genobuf, int idx, GenoBufItem* gbuf);
    void end_geno_double_pgen();
    void read_geno_pgen(const std::vector<uint32_t>& extract_index);

    // BED
    int bed_raw_geno_buf1_ptr_size_; // how many 64bit geno of raw sample save
    int mask_ptr_size_;
    int miss_ptr_size_;
    uint32_t raw_sample_ct_;
    uint32_t keep_sample_ct_;

    uintptr_t* keep_mask_ptr_ = nullptr;
    uintptr_t* keep_mask_inter_ptr_ = nullptr;

    uint32_t keep_male_sample_ct_;

    std::vector<uint32_t> keep_sex_index_; // in the raw index of fam
    uintptr_t* sex_mask_ptr_ = nullptr;
    uintptr_t* sex_mask_inter_ptr_ = nullptr;

    std::vector<uint32_t> keep_male_index_; // in raw index of fam
    std::vector<uint32_t> keep_male_extract_index_;
    uintptr_t* male_mask_ptr_ = nullptr;
    uintptr_t* male_mask_inter_ptr_ = nullptr;

    // BGEN
    int bgen_raw_geno_buf1_ptr_size_;

    // PGEN
    int pgen_geno_buf1_ptr_size_;
    int pgen_geno_ptr_size_;
    int pgen_dosage_present_ptr_size_;
    int pgen_dosage_main_ptr_size_;

    std::ofstream os_out_;
    std::vector<char> os_buf_;
    uint32_t num_marker_output_ = 0;

    // main funcs
    void process_recodet();
    bool b_recode_save_miss_ = false;
    void recode_func(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index);

    void process_freq();
    void freq_func(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index);
};
