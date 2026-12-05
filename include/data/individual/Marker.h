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
    // Typed construction options for the reader, mirroring the neutral loader
    // state map keys. Multi-file entries keep the
    // delimiter-separated string that read_mbim/read_mpvar/read_mbgen split.
    struct Options {
        std::string bim_file_;               // --bfile/--bim/--bpfile ("marker_file")
        std::string multi_bim_file_;         // --mbfile/--mbpfile ("m_file")
        std::string pvar_file_;              // --pfile ("pvar_file")
        std::string multi_pvar_file_;        // --mpfile ("m_pvar")
        std::string bgen_file_;              // --bgen
        std::string multi_bgen_file_;        // --mbgen ("mbgen_file")
        std::string extract_file_;           // --extract
        std::string exclude_file_;           // --exclude
        std::string update_ref_allele_file_; // --update-ref-allele
        int start_chr_ = 0;                  // lower chromosome bound ("start_chr")
        int end_chr_ = 26;                   // upper chromosome bound ("end_chr"; last_chr_autosome_ + 4 by default)
        int last_chr_autosome_ = 22;         // --autosome-num ("last_chr_autosome")
    };

    Marker();
    explicit Marker(const Options& options);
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

    // CLI-neutral marker input for the v2 loaders; configure_input() replaces
    // the static loader state with typed fields. BGEN/PGEN sources keep the
    // raw flag shapes: bgen_file_ is the full .bgen path, mbgen_file_/
    // mpfile_/mbpfile_ are prefix-list files the loader expands, pfile_ is
    // suffixed with .pvar and bpfile_ with .bim.
    // autosome_ forces the 1..autosome_num_ span; an explicit chromosome_
    // survives that forcing but must stay within the autosome range, matching
    // the legacy --chr/--autosome interaction.
    struct InputOptions {
        std::string bfile_;
        std::string mbfile_;
        std::string bgen_file_;
        std::string mbgen_file_;
        std::string pfile_;
        std::string bpfile_;
        std::string mpfile_;
        std::string mbpfile_;
        std::string extract_file_;
        std::string exclude_file_;
        std::string update_ref_allele_file_;
        int chromosome_ = 0; // 0 = unset
        bool autosome_ = false;
        int autosome_num_ = 22;
    };
    static void configure_input(const InputOptions& options);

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
    // Typed view of the neutral loader state above; feeds the default ctor.
    static Options state_options();
    Options opts_; // typed options snapshot for the constructed instance
    std::vector<std::string> read_snplist(std::string snplist_file);
    void read_bgen_index(std::string bgen_file);
    std::map<std::string, uint8_t> chr_maps_;
    std::vector<MarkerParam> marker_params_;

    friend class Geno;
};
