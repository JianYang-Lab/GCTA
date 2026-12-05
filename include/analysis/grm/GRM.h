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

    static int register_option(std::map<std::string, std::vector<std::string>>& options_in);
    static void process_main();
    static void process_cutoff(const OperationOptions& options);
    static void process_unify(const OperationOptions& options);
    static void process_subtract(const OperationOptions& options);
    void process_make_grm();
    void process_make_grmx();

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

    GenoBufItem* gbufitems_ = nullptr;

    // Just for testing
#ifndef NDEBUG
    FILE* o_geno0;
    FILE* o_mask0;
#endif
};
