/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   New implementation: holds phenotype information in plink format

   Developed by Zhili Zheng<zhilizheng@outlook.com>, 2017

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

class Pheno {
  public:
    // Typed construction options for the reader, mirroring the neutral
    // loader-state map keys of the other data modules.
    struct Options {
        std::string fam_file_;                 // --bfile/--fam/--bpfile ("pheno_file")
        std::string sample_file_;              // --sample
        std::string psam_file_;                // --pfile
        std::string multi_fam_file_;           // --mbfile/--mbpfile ("mpheno_file")
        std::string multi_psam_file_;          // --mpfile ("mpsam_file")
        std::string keep_file_;                // --keep
        std::string remove_file_;              // --remove
        std::string external_pheno_file_;      // --pheno ("qpheno_file")
        int trait_column_ = 1;                 // --mpheno, 1-based column in the external phenotype file
        std::string legacy_trait_column_text_; // raw legacy --mpheno text; parsed at the original constructor point
        std::string sex_file_;                 // --update-sex
        bool filter_sex_ = false;              // --filter-sex
    };

    Pheno();
    explicit Pheno(const Options& options);
    uint8_t get_mask(uint32_t ori_index);
    void filter_sex();
    uint32_t count_raw() const;
    static void set_keep(std::vector<std::string>& indi_marks, std::vector<std::string>& marks, std::vector<uint32_t>& keeps, bool is_keep);
    static void reinit_rm(std::vector<uint32_t>& keeps, std::vector<uint32_t>& rms, int total_sample_number);
    uint32_t count_keep() const;
    uint32_t count_male();
    std::vector<std::string> get_id(int from_index, int to_index, std::string delim = "\t");
    std::vector<uint32_t>& get_index_keep();
    void get_pheno(std::vector<std::string>& ids, std::vector<double>& pheno_values);
    void save_pheno(std::string filename);
    void filter_keep_index(std::vector<uint32_t>& k_index);
    void get_mask_bit(uint64_t* maskp);
    uint32_t get_seed();

    std::vector<uint32_t>& get_sex_valid_raw_index();
    std::vector<uint32_t>& get_male_raw_index();
    std::vector<uint32_t>& get_male_extract_index();

    static std::vector<std::string> read_sublist(std::string sublist_file, std::vector<std::vector<double>>* phenos = nullptr, std::vector<int>* keep_row = nullptr);

    // CLI-neutral sample input for the v2 loaders; configure_input() replaces
    // the static loader state with typed fields. The BGEN/PGEN sources keep
    // the raw flag shapes: sample_file_ pairs with BGEN input, pfile_ is
    // suffixed with .psam, bpfile_ with .fam and the mpfile_/mbpfile_ lists
    // expand to .psam entries.
    struct InputOptions {
        std::string bfile_;
        std::string mbfile_;
        std::string sample_file_;
        std::string pfile_;
        std::string bpfile_;
        std::string mpfile_;
        std::string mbpfile_;
        std::string keep_file_;
        std::string remove_file_;
        std::string update_sex_file_;
    };
    static void configure_input(const InputOptions& options);

  private:
    std::vector<std::string> fid_;
    std::vector<std::string> pid_;
    std::vector<std::string> mark_;
    std::vector<std::string> fa_id_;
    std::vector<std::string> mo_id_;
    std::vector<int8_t> sex_;
    std::vector<double> pheno_;
    std::vector<uint32_t> index_keep_;
    std::vector<uint32_t> index_rm_;

    std::vector<uint32_t> index_keep_sex_;
    std::vector<uint32_t> index_keep_male_;
    std::vector<uint32_t> index_keep_male_extract_; // in the sex valid

    std::vector<int> block8_rm_;
    std::vector<uint8_t> mask_rm_;
    int num_ind_ = 0;
    int num_rm_ = 0;
    int num_keep_ = 0;

    void read_fam(std::string fam_file);
    void read_sample(std::string sample_file);
    void read_psam(std::string psam_file);
    void read_check_mp_sample(std::string sample_files);
    void update_pheno(std::vector<std::string>& indi_marks, std::vector<double>& phenos);
    void update_sex(std::vector<std::string>& indi_marks, std::vector<double>& sex);
    void reinit();

    static std::map<std::string, std::string> options_;
    // Typed view of the neutral loader state above, feeding the default
    // constructor the way the typed configure_input()/data paths set it.
    static Options state_options();
    friend class Geno;
};
