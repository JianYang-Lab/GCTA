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
#include "individual/Geno.h"
#include "individual/Marker.h"
#include "individual/Pheno.h"

#include "infra/constants.hpp"
#include "infra/mem.hpp"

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
        posix_mem_free(grm);
        posix_mem_free(pairSnpCounts);
        posix_mem_free(cmask_buf);
        if (lookup_GRM_table) delete[] lookup_GRM_table;
        if (sub_miss) delete[] sub_miss;
        if (geno_buf) posix_mem_free(geno_buf);
        if (mask_buf) posix_mem_free(mask_buf);
        if (geno) delete geno;
    };

    void calculate_GRM(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex);
    void calculate_GRM_blas(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex);

    void N_thread(int grm_index_from, int grm_index_to, const uintptr_t* cmask);
    void allocate_N();
    void deduce_GRM();
    std::vector<uint32_t> divide_parts(uint32_t from, uint32_t to, uint32_t requested_parts);
    std::vector<uint32_t> divide_parts_mem(uint32_t n_sample, uint32_t requested_parts);

    static int registerOption(std::map<std::string, std::vector<std::string>>& options_in);
    static void processMain();
    void processMakeGRM();
    void processMakeGRMX();

    void loop_block(std::vector<std::function<void(double* grm_values, int num_block)>> callbacks = std::vector<std::function<void(double* grm_values, int num_block)>>());
    void cut_rel(float thresh, bool no_grm = false);
    void prune_fam(float thresh, bool isSparse = true, float* val = nullptr);
    void unify_grm(std::string mgrm_file, std::string out_file);
    void subtract_grm(std::string mgrm_file, std::string out_file);

  private:
    Pheno* pheno = nullptr;
    Marker* marker = nullptr;
    Geno* geno = nullptr;
    std::vector<uint32_t> index_keep;
    uint32_t part;
    uint32_t num_parts;
    uint32_t num_individual;
    uint64_t num_grm;
    std::pair<uint32_t, uint32_t> part_keep_indices; // the index in pheno keep index;
    std::vector<std::pair<int, int>> index_grm_pairs;

    double* grm = nullptr;
    uint32_t* pairSnpCounts = nullptr;
    uint64_t numPairEntries = 0;
    bool hasMissing = false;
    uint32_t* sub_miss = nullptr; // sample miss in all markers

    //========
    // for byte style calculation
    uint16_t* geno_buf = nullptr;  // genotype buffer tranpose
    uint16_t* mask_buf = nullptr;  // mask of genotype
    uint64_t* cmask_buf = nullptr; // sample count mask //used in both byte or blas
    int cur_num_block = 0;
    int finished_marker = 0;
    const static int num_marker_block = 5;
    const static int num_lookup_table = 8 * 8 * 8 * 8 * 8;

    const static int num_cmask_block = 60;

    double GRM_table[Constants::NUM_MARKER_READ][8];
    double (*lookup_GRM_table)[num_lookup_table] = nullptr;

    std::vector<uint16_t> elements = {0, 2, 3, 4, 5, 6, 7};
    uint64_t num_byte_geno;
    uint64_t num_byte_cmask;
    int reg_bit_width;
    int num_grm_handle;
    int num_count_handle;
    int num_block_handle;
    int num_marker_process_block;
    //====
    // end for byte style calculation

    bool bBLAS;
    double* stdGeno = nullptr;

    void output_id();

    std::string o_name;

    static std::map<std::string, std::string> options;
    static std::map<std::string, double> options_d;
    static std::map<std::string, bool> options_b;
    static std::vector<std::string> processFunctions;

    std::string grm_file;
    int num_byte_buffer;
    uint64_t num_subjects;
    std::vector<std::string> grm_ids;
    const int num_byte_GRM_read = 100 * 1024 * 1024;
    std::vector<uint64_t> byte_part_grms;

    void outBinFile(FILE* sFile, FILE* dFile);

    bool isDominance = false;
    bool isMtd = false;
    int nMarkerBlock = 128;
    std::vector<double> sd;
    uint32_t numValidMarkers = 0;

    GenoBufItem* gbufitems = nullptr;

    // Just for testing
#ifndef NDEBUG
    FILE* o_geno0;
    FILE* o_mask0;
#endif
};
