/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   New implementation: SNPs information in plink format.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <utility>
#include <vector>

struct MarkerInfo {
    std::string chr_;
    std::string name_;
    uint32_t pd_;
    std::vector<std::string> alleles_;
    bool a_rev_;
};

struct MarkerParam {
    uint32_t raw_count_snp_;
    uint32_t raw_count_sample_; // if unknown, 0;
    int compress_format_;       // -1, don't know;
    uint64_t pos_geno_data_start_;
};

class Marker {

  public:
    Marker();
    uint32_t count_raw(int part = -1);
    uint32_t count_extract();
    uint32_t get_raw_index(uint32_t extracted_index);
    std::vector<uint32_t>& get_extract_index();         // return the raw index for autosome;
    std::vector<uint32_t> get_extract_index_autosome(); // return the extract index for autosome; //not raw index
    std::vector<uint32_t> get_extract_index_x();
    int get_m_index(uint32_t raw_index);
    void get_start_pos_size(uint32_t raw_index, uint64_t& pos, uint64_t& size);
    bool is_effec_rev(uint32_t extracted_index);
    bool is_effec_rev_raw(uint32_t raw_index);
    std::string get_marker(int rawindex, bool bflip = false);
    std::string get_marker_str_extract(int extractindex, bool bflip = false);
    static int register_option(std::map<std::string, std::vector<std::string>>& options_in);
    static void process_main();
    static MarkerInfo extract_bgen_marker_info(FILE* h_bgen, uint64_t& pos);
    static MarkerParam get_bgen_marker_param(FILE* h_bgen, std::string& outputs);
    void extract_marker(std::vector<std::string> markers, bool is_extract);
    void reset_exclude();
    void keep_raw_index(const std::vector<uint32_t>& keep_index);
    void keep_extracted_index(const std::vector<uint32_t>& keep_index);
    // field_return holds zero-based columns to copy; a negative index selects the last non-empty column.
    void match_snp_list_file(std::string filename, int num_min_fields, const std::vector<int>& field_return, std::vector<std::string>& fields, std::vector<bool>& a_rev, bool update_a_rev = false);
    void save_marker(std::string filename);
    std::vector<uint32_t> get_next_window_index(uint32_t cur_marker_index, uint32_t window, bool& chr_ends, bool& is_x, bool ret_raw = true);
    uint32_t get_next_size(const std::vector<uint32_t>& raw_ref, uint32_t cur_extract_index, uint32_t num, int& file_index, bool& chr_ends, uint8_t& is_sex_xy);
    uint32_t get_next_window_size(uint32_t cur_marker_index, uint32_t window);

    MarkerParam get_marker_params(int part_num);
    uint8_t map_chr(std::string chr_str, bool& success);

    uint64_t get_max_geno_marker_uptr_size() const;
    std::vector<std::pair<std::string, std::vector<uint32_t>>> read_gene(std::string gfile);

  private:
    std::vector<uint8_t> chr_;
    std::vector<std::string> name_;
    std::vector<float> gd_;
    std::vector<uint32_t> pd_;
    std::vector<std::string> a1_;
    std::vector<std::string> a2_;
    std::vector<bool> a_rev_; // effect allele;
    std::vector<uint64_t> byte_start_;
    std::vector<uint64_t> byte_size_;
    std::vector<uint32_t> raw_limits_;

    // bgen
    uint64_t max_geno1_byte_size_ = 0;

    std::vector<uint32_t> index_extract_;
    std::vector<uint32_t> index_exclude_;
    uint32_t num_marker_;
    uint32_t num_extract_;
    uint32_t num_exclude_;

    void read_bim(std::string bim_file);
    void read_mbim(std::string bim_file);
    void read_mbgen(std::string mbgen_file);

    void read_pvar(std::string pvar_file);
    void read_mpvar(std::string mpvar_file);

    static std::map<std::string, std::string> options_;
    static std::map<std::string, int> options_i_;
    static void add_one_file_option(std::string key_store, std::string append_string, std::string key_name,
                                    std::map<std::string, std::vector<std::string>> options_in);
    std::vector<std::string> read_snplist(std::string snplist_file);
    void read_bgen_index(std::string bgen_file);
    std::map<std::string, uint8_t> chr_maps_;
    std::vector<MarkerParam> marker_params_;

    friend class Geno;
};
