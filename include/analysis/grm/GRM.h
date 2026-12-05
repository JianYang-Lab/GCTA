/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   New implementation: generate, read and process GRM.

   Depends on the class of genotype

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once
#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include "infra/aligned_memory.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

class GRM {
  public:
    GRM(Pheno* initial_pheno, Marker* initial_marker);
    GRM();
    ~GRM() {
        posix_mem_free(grm_);
        posix_mem_free(pair_snp_counts_);
        posix_mem_free(cmask_buf_);
        if (lookup_grm_table_) delete[] lookup_grm_table_;
        if (sub_miss_) delete[] sub_miss_;
        if (geno_buf_) posix_mem_free(geno_buf_);
        if (mask_buf_) posix_mem_free(mask_buf_);
        if (geno_) delete geno_;
    };

    void calculate_grm(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index);
    void calculate_grm_blas(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index);

    void n_thread(int grm_index_from, int grm_index_to, const uintptr_t* cmask);
    void allocate_n();
    void deduce_grm();
    std::vector<uint32_t> divide_parts(uint32_t from, uint32_t to, uint32_t requested_parts);
    std::vector<uint32_t> divide_parts_mem(uint32_t n_sample, uint32_t requested_parts);

    struct OperationOptions {
        std::string grm_file_;
        std::string grm_list_file_;
        std::string output_prefix_;
        std::string keep_file_;
        std::string remove_file_;
        double cutoff_ = 0.0;
        bool no_grm_ = false;
        bool cutoff_detail_ = false;
    };

    static void process_cutoff(const OperationOptions& options);
    static void process_unify(const OperationOptions& options);
    static void process_subtract(const OperationOptions& options);
    void process_make_grm();
    void process_make_grmx();

    // Typed entry for the v2 BLAS construction; reproduces the legacy
    // --make-grm/--make-grm-d/--make-grm-xchr/--make-grm-part modifiers
    // without a flag-map detour. output_prefix_ already carries any
    // .part_N_M suffix resolved by the caller.
    struct ConstructionOptions {
        std::string bfile_;
        std::string mbfile_;
        // BGEN/PGEN sources in the raw flag shapes; configure_input()
        // expands/suffixes them exactly like the raw registrations.
        std::string bgen_file_;
        std::string mbgen_file_;
        std::string sample_file_;
        std::string pfile_;
        std::string bpfile_;
        std::string mpfile_;
        std::string mbpfile_;
        std::string output_prefix_;
        std::string keep_file_;
        std::string remove_file_;
        std::string extract_file_;
        std::string exclude_file_;
        std::string update_ref_allele_file_;
        std::string update_freq_file_;
        std::string update_sex_file_;
        int chromosome_ = 0; // 0 = unset
        bool autosome_ = false;
        int autosome_num_ = 22;
        double maf_ = 0.0;
        double max_maf_ = 0.5;
        double geno_rate_ = 1.0;
        double info_score_ = 0.0;
        int algorithm_ = 0;            // > 0 selects the non-standardized (mtd) mode
        int dosage_compensation_ = -1; // -1 default, 0 none, 1 full
        double hard_call_thresh_ = 0.9;
        bool dosage_call_ = false;
        uint32_t num_parts_ = 1;
        uint32_t part_ = 1;
        bool dominance_ = false;
        bool xchr_ = false;
        bool sparse_ = false;
        double sparse_cutoff_ = 0.05;
    };
    static void process_construction(const ConstructionOptions& options);

    // Typed entry for --make-bK/--make-bK-sparse; keeps the original
    // prune_fam outputs (sparse .grm.sp or dense .grm.bin/.grm.N.bin).
    struct BigKOptions {
        std::string grm_file_;
        std::string output_prefix_;
        std::string keep_file_;
        std::string remove_file_;
        double cutoff_ = 0.0;
        bool sparse_ = false;
        double custom_value_ = 0.0;
        bool has_custom_value_ = false;
    };
    static void process_big_k(const BigKOptions& options);

    void loop_block(std::vector<std::function<void(double* grm_values, int num_block)>> callbacks = std::vector<std::function<void(double* grm_values, int num_block)>>());
    void cut_rel(float thresh, bool no_grm = false);
    void prune_fam(float thresh, bool is_sparse = true, float* val = nullptr);
    void unify_grm(std::string mgrm_file, std::string out_file);
    void subtract_grm(std::string mgrm_file, std::string out_file);

  private:
    Pheno* pheno_ = nullptr;
    Marker* marker_ = nullptr;
    Geno* geno_ = nullptr;
    std::vector<uint32_t> index_keep_;
    uint32_t part_;
    uint32_t num_parts_;
    uint32_t num_individual_;
    uint64_t num_grm_;
    std::pair<uint32_t, uint32_t> part_keep_indices_; // the index in pheno keep index;
    std::vector<std::pair<int, int>> index_grm_pairs_;

    double* grm_ = nullptr;
    uint32_t* pair_snp_counts_ = nullptr;
    uint64_t num_pair_entries_ = 0;
    bool has_missing_ = false;
    uint32_t* sub_miss_ = nullptr; // sample miss in all markers

    //========
    // for byte style calculation
    uint16_t* geno_buf_ = nullptr;  // genotype buffer tranpose
    uint16_t* mask_buf_ = nullptr;  // mask of genotype
    uint64_t* cmask_buf_ = nullptr; // sample count mask //used in both byte or blas
    int cur_num_block_ = 0;
    int finished_marker_ = 0;
    const static int num_marker_block_ = 5;
    const static int num_lookup_table_ = 8 * 8 * 8 * 8 * 8;

    const static int num_cmask_block_ = 60;

    double grm_table_[Geno::MARKERS_PER_BLOCK][8];
    double (*lookup_grm_table_)[num_lookup_table_] = nullptr;

    std::vector<uint16_t> elements_ = {0, 2, 3, 4, 5, 6, 7};
    uint64_t num_byte_geno_;
    uint64_t num_byte_cmask_;
    int reg_bit_width_;
    int num_grm_handle_;
    int num_count_handle_;
    int num_block_handle_;
    int num_marker_process_block_;
    //====
    // end for byte style calculation

    bool b_blas_;
    double* std_geno_ = nullptr;

    void output_id();

    std::string o_name_;

    static std::map<std::string, std::string> options_;
    static std::map<std::string, double> options_d_;
    static std::map<std::string, bool> options_b_;
    static std::vector<std::string> process_functions_;

    static void set_operation_options(const OperationOptions& options);
    static void set_construction_options(const ConstructionOptions& options);
    static void set_big_k_options(const BigKOptions& options);
    // Shared execution paths of the typed entries.
    static void run_make_grm(bool xchr);
    static void run_make_fam();

    std::string grm_file_;
    int num_byte_buffer_;
    uint64_t num_subjects_;
    std::vector<std::string> grm_ids_;
    const int num_byte_grm_read_ = 100 * 1024 * 1024;
    std::vector<uint64_t> byte_part_grms_;

    void out_bin_file(FILE* s_file, FILE* d_file);

    bool is_dominance_ = false;
    bool is_mtd_ = false;
    int n_marker_block_ = 128;
    std::vector<double> sd_;
    uint32_t num_valid_markers_ = 0;

    // BLAS partition geometry, hoisted from calculate_grm_blas function-local
    // statics so in-process GRM instances cannot share stale values.
    int blas_num_part_ = 0;
    int blas_num_total_ = 0;
    int blas_n_sample_ = 0;
    int blas_s_n_ = 0;
    int blas_bytes_std_geno_ = 0;
    int blas_num_n_sample_block_ = 0;

    GenoBufItem* gbufitems_ = nullptr;
};
